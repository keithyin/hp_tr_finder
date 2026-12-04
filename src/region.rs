//! 命中区间容器（`Region2Motif`）与区间工具函数（扩区、合并）。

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
            (key.0..key.1).into_iter().for_each(|pos| {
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

/// 将命中区间左右各扩区 left/right bp，边界 clamp 到 [0, len]。
pub fn expand_regions(regions: &mut [(usize, usize)], left: usize, right: usize, len: usize) {
    for region in regions {
        region.0 = region.0.saturating_sub(left).min(len);
        region.1 = (region.1 + right).min(len);
    }
}

/// 合并重叠或相邻的区间，返回按起点升序的合并结果。
pub fn merge_region(regions: &mut [(usize, usize)]) -> Vec<(usize, usize)> {
    let mut result = vec![];
    if regions.is_empty() {
        return result;
    }

    regions.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    result.push(regions[0]);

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

        // 重叠与相邻合并
        let mut regions = vec![(4, 9), (2, 3), (1, 4)];
        assert_eq!(merge_region(&mut regions), vec![(1, 9)]);
        let mut regions = vec![(0, 5), (5, 10), (20, 25)];
        assert_eq!(merge_region(&mut regions), vec![(0, 10), (20, 25)]);
    }
}
