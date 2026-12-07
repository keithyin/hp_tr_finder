//! 命中区间容器（`Region2Motif`）与区间工具函数（扩区、合并）、
//! `(motif)N` 标注解析。

use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
};

/// Maps a sequence position to the regions containing it: `pos -> [(region, motif), ...]`.
pub type Pos2Regions<T> = HashMap<usize, Vec<((usize, usize), T)>>;

/// 坐标约定：`Region2Motif` 中 `(start, end)` 键的解释方式。
///
/// 内部扫描、扩区（`expand_one` / `expand_regions`）与合并（`merge_regions`）
/// 工具函数始终基于 0-based 半开区间；坐标约定只在 finder 输出层生效。
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum CoordinateSystem {
    /// 0-based 半开区间 `[start, end)`（默认约定）。
    #[default]
    ZeroBased,
    /// 1-based 闭区间 `[start, end]`（TRF 风格）：0-based 半开 `(s, e)`
    /// 转换为 `(s + 1, e)`。
    OneBased,
}

impl CoordinateSystem {
    /// 该约定下 `(start, end)` 键对应的 0-based 半开区间，供
    /// `flatten` / `to_interval_search_tree` 按约定解释键。
    pub(crate) fn zero_based_half_open(&self, key: (usize, usize)) -> (usize, usize) {
        match self {
            CoordinateSystem::ZeroBased => key,
            CoordinateSystem::OneBased => (key.0 - 1, key.1),
        }
    }
}

#[derive(Debug, Clone)]
pub struct Region2Motif<T> {
    // (usize, usize) -> (start, end)
    pub(crate) value: HashMap<(usize, usize), T>,
    coordinate_system: CoordinateSystem,
}

impl<T> Region2Motif<T>
where
    T: Clone,
{
    /// 坐标约定（`(start, end)` 键的解释方式）。
    pub fn coordinate_system(&self) -> CoordinateSystem {
        self.coordinate_system
    }

    /// 转换为指定坐标约定（已是该约定时原样返回）：键整体平移
    /// （0-based → 1-based 为 `(s + 1, e)`，反向为 `(s - 1, e)`），
    /// 值（`(motif)N` 标注）不变。`flatten` / `to_interval_search_tree`
    /// 随之按新约定解释键。
    pub fn into_coordinate_system(self, coordinate_system: CoordinateSystem) -> Self {
        if self.coordinate_system == coordinate_system {
            return self;
        }
        let value = self
            .value
            .into_iter()
            .map(|((start, end), motif)| match coordinate_system {
                CoordinateSystem::OneBased => ((start + 1, end), motif),
                CoordinateSystem::ZeroBased => ((start - 1, end), motif),
            })
            .collect();
        Self {
            value,
            coordinate_system,
        }
    }

    pub fn to_interval_search_tree(&self) -> intervaltree::IntervalTree<usize, T> {
        intervaltree::IntervalTree::from_iter(self.value.iter().map(|(&key, value)| {
            let (start, end) = self.coordinate_system.zero_based_half_open(key);
            (start..end, value.clone())
        }))
    }

    pub fn flatten(&self) -> Pos2Regions<T> {
        let mut result = HashMap::new();

        self.value.iter().for_each(|(&key, value)| {
            let (start, end) = self.coordinate_system.zero_based_half_open(key);
            (start..end).for_each(|pos| {
                result
                    .entry(pos)
                    .or_insert(vec![])
                    .push((key, value.clone()));
            });
        });

        result
    }
}

impl<T> Default for Region2Motif<T> {
    fn default() -> Self {
        Self {
            value: HashMap::new(),
            coordinate_system: CoordinateSystem::default(),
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

    #[test]
    fn test_coordinate_system_conversion() {
        // 默认约定为 0-based 半开；同约定转换原样返回
        let mut zero: Region2Motif<u32> = Region2Motif::default();
        assert_eq!(zero.coordinate_system(), CoordinateSystem::ZeroBased);
        zero.insert((0, 16), 4);
        zero.insert((20, 26), 3);

        let one = zero
            .clone()
            .into_coordinate_system(CoordinateSystem::OneBased);
        assert_eq!(one.coordinate_system(), CoordinateSystem::OneBased);
        let mut keys: Vec<_> = one.iter().map(|(&k, _)| k).collect();
        keys.sort();
        assert_eq!(keys, vec![(1, 16), (21, 26)]);

        // 往返转换恢复原键
        let round = one.into_coordinate_system(CoordinateSystem::ZeroBased);
        let mut keys: Vec<_> = round.iter().map(|(&k, _)| k).collect();
        keys.sort();
        assert_eq!(keys, vec![(0, 16), (20, 26)]);
    }

    #[test]
    fn test_flatten_and_interval_tree_respect_coordinate_system() {
        // 1-based 闭区间 (1, 16) 与 0-based 半开 [0, 16) 覆盖相同的位置集合
        let mut zero: Region2Motif<u32> = Region2Motif::default();
        zero.insert((0, 16), 4);
        let one = zero.into_coordinate_system(CoordinateSystem::OneBased);

        let flattened = one.flatten();
        let positions: std::collections::BTreeSet<_> = flattened.keys().copied().collect();
        assert_eq!(
            positions,
            (0..16).collect::<std::collections::BTreeSet<_>>()
        );
        assert_eq!(
            flattened[&0],
            vec![((1, 16), 4)],
            "region 保留输出约定下的键"
        );

        let tree = one.to_interval_search_tree();
        let hits: Vec<_> = tree
            .query(0..16)
            .map(|element| (element.range.clone(), element.value))
            .collect();
        assert_eq!(hits, vec![(0..16, 4)]);
        assert!(tree.query(16..20).next().is_none());
    }
}
