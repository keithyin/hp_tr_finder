//! 命中区间容器（`Region2Motif`）与区间工具函数（扩区、合并）、
//! `(motif)N` 标注解析。

use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
};

/// Maps a sequence position to the regions containing it: `pos -> [(region, motif), ...]`.
pub type Pos2Regions<T> = HashMap<usize, Vec<((usize, usize), T)>>;

#[derive(Debug)]
pub struct Region2Motif<T> {
    // (usize, usize) -> (start, end)
    pub(crate) value: HashMap<(usize, usize), T>,
}

impl<T> Region2Motif<T>
where
    T: Clone,
{
    pub fn to_interval_search_tree(&self) -> intervaltree::IntervalTree<usize, T> {
        intervaltree::IntervalTree::from_iter(
            self.value
                .iter()
                .map(|(key, value)| (key.0..key.1, value.clone())),
        )
    }

    pub fn flatten(&self) -> Pos2Regions<T> {
        let mut result = HashMap::new();

        self.value.iter().for_each(|(key, value)| {
            (key.0..key.1).for_each(|pos| {
                result
                    .entry(pos)
                    .or_insert(vec![])
                    .push(((key.0, key.1), value.clone()));
            });
        });

        result
    }
}

impl<T> Default for Region2Motif<T> {
    fn default() -> Self {
        Self {
            value: HashMap::new(),
        }
    }
}

impl<T> Deref for Region2Motif<T>
where
    T: Sized,
{
    type Target = HashMap<(usize, usize), T>;
    fn deref(&self) -> &Self::Target {
        &self.value
    }
}
impl<T> DerefMut for Region2Motif<T>
where
    T: Sized,
{
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.value
    }
}

/// 从 `(motif)N` 标注中提取 motif 部分；DNA motif 不含括号。
pub fn pattern_motif(pattern: &str) -> &str {
    &pattern[pattern.find('(').unwrap() + 1..pattern.rfind(')').unwrap()]
}

/// 单个命中区间左右各扩区 left/right bp，边界 clamp 到 [0, len]。
pub fn expand_one(region: (usize, usize), left: usize, right: usize, len: usize) -> (usize, usize) {
    (
        region.0.saturating_sub(left).min(len),
        (region.1 + right).min(len),
    )
}

/// 将命中区间左右各扩区 left/right bp，边界 clamp 到 [0, len]。
pub fn expand_regions(regions: &mut [(usize, usize)], left: usize, right: usize, len: usize) {
    for region in regions {
        *region = expand_one(*region, left, right, len);
    }
}

/// 合并重叠或相邻的区间，返回按起点升序的合并结果。
pub fn merge_regions(mut regions: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
    if regions.is_empty() {
        return vec![];
    }

    regions.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut result = vec![regions[0]];

    for region in &regions[1..] {
        let last = result.last_mut().unwrap();
        if last.1 >= region.0 {
            last.1 = last.1.max(region.1);
        } else {
            result.push(*region);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_expand_and_merge_regions() {
        // 扩区保持输入顺序，不排序
        let mut regions = vec![(10, 20), (0, 5)];
        expand_regions(&mut regions, 3, 3, 30);
        assert_eq!(regions, vec![(7, 23), (0, 8)]);

        // 单区间扩区：左端 saturating，右端 clamp
        assert_eq!(expand_one((1, 28), 3, 3, 30), (0, 30));
        assert_eq!(expand_one((10, 20), 2, 5, 15), (8, 15));

        // 重叠与相邻合并
        assert_eq!(merge_regions(vec![(4, 9), (2, 3), (1, 4)]), vec![(1, 9)]);
        assert_eq!(
            merge_regions(vec![(0, 5), (5, 10), (20, 25)]),
            vec![(0, 10), (20, 25)]
        );
        // 空输入
        assert!(merge_regions(vec![]).is_empty());
    }

    #[test]
    fn test_pattern_motif() {
        assert_eq!(pattern_motif("(AT)6"), "AT");
        assert_eq!(pattern_motif("(A)3"), "A");
        assert_eq!(pattern_motif("(ACGAC)2"), "ACGAC");
    }
}
