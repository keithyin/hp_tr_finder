//! 命中冗余去重：旋转冗余去重（同周期起点错位 < 周期）与嵌套冗余去重
//! （完全包含时按拷贝数裁决），正则与 kmer 两条查找路径共用。

use std::{borrow::Borrow, collections::HashMap, fmt::Debug};

use crate::region::Region2Motif;

/// `(motif)N` 中的 motif 部分；DNA motif 不含括号。
fn pattern_motif(pat: &str) -> &str {
    &pat[pat.find('(').unwrap() + 1..pat.rfind(')').unwrap()]
}

/// tr-finder v2 旋转冗余去重：同周期 p 内，起点错位量 shift ∈ [0, p-1] 的命中
/// 视为同一 TR 的循环旋转冗余（如 (AT) 6-15 与 (TA) 7-16），保留起点最靠左的
/// 一条（同起点取 end 更大者）；shift ≥ p 一律保留，即使区间重叠（如边界共享型
/// 相邻 TR：AAT×2 0-6 与 TGG×2 5-11 是两个真实 TR，shift=5 ≥ p=3）。跨周期
/// 重叠（如 (AT) 与 (ATG)）是真实的不同注释，天然不受影响。shift=0 在真实数据
/// 中不可能出现（同起点同周期意味着同一 motif，而贪婪匹配下同 motif 命中互不
/// 重叠），仅作防御性 tie-break 处理。
///
/// 正确性依据（详见 tr-finder docs/rotation-dedup.md）：
/// 1. 同一 TR 的旋转命中起点必落在第一个命中的第一个重复单元内，故 shift ∈ [1, p-1]；
///    shift=0 意味着同一 motif，而贪婪匹配下同一 motif 命中互不重叠，矛盾。
/// 2. min_repeats ≥ 2 时，shift < p 的两个不同 motif 命中，后者的第一个完整单元
///    整体落在前者的周期区间内部，必为前者的旋转，即同一 TR。
///
/// 前置条件：motif 均 primitive（motif 长度 = 最小周期，由 generate_motifs /
/// simplify_motif 保证），min_repeats ≥ 2。
pub(crate) fn dedup_rotation_hits<Pat>(region2motif: Region2Motif<Pat>) -> Region2Motif<Pat>
where
    Pat: From<String> + Clone + Borrow<String> + Debug,
{
    let mut hits: Vec<_> = region2motif
        .value
        .into_iter()
        .map(|((start, end), pat)| {
            let period = pattern_motif(pat.borrow()).len();
            (start, end, period, pat)
        })
        .collect();

    // start 升序（同起点取 end 更大者）——保留起点最靠左的一条
    hits.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));

    let mut kept_starts: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut result = Region2Motif::default();
    for (start, end, period, pat) in hits {
        // 每个 period 已保留命中的起点按 start 升序（恒 <= 当前命中起点）。
        // 同周期已保留命中的相邻起点间距恒 >= period，故 shift < period 的窗口内
        // 最多只有最后一个起点，只需与它比较（O(1)），无需线性扫描整个列表；
        // 保留起点列表也无需按周期清理：shift 比较天然跨不同 TR 位置安全。
        let starts = kept_starts.entry(period).or_default();
        if starts.last().is_some_and(|&s| start - s < period) {
            continue;
        }
        starts.push(start);
        result.insert((start, end), pat);
    }

    result
}

/// 嵌套冗余去重：外层命中完全包含内层命中时，按拷贝数 copies = (end-start)/period
/// 裁决——内层 copies > 外层 → 仅保留内层（删外层）；内层 copies ≤ 外层 →
/// 保留外层（删内层）。典型场景：unit-4 motif（如 GAAA、CCCT、CGCC）内部含
/// ≥3 连同种碱基，unit-1 同聚物正则在每个重复单元内独立命中，产出与外层 TR
/// 完全嵌套的同聚物注释（详见 docs/known-issues.md 问题一）。
///
/// 正确性依据：
/// 1. 同一外层 TR 内部所有完全嵌套的同聚物命中 copies 一致——精确周期结构的
///    内部 run 长度由 motif 决定，与相位无关；
/// 2. 周期 p、q 的两条精确 TR 互相嵌套需要长度 ≥ p+q-gcd(p,q) 的双周期窗口
///    （Fine–Wilf 定理），这会强制公共周期使外层 motif 非最简，已被 primitive
///    过滤排除。故"同一外层既有更强内层又有更弱内层"的裁决冲突在可达数据中
///    不会出现；即便出现，逐对独立标记，结果仍是确定性的（"仅保留内层"生效，
///    弱内层随被删外层一起消失）。
///
/// 命中区间作为 HashMap key 天然唯一，包含关系必为严格包含；完全嵌套判定
/// 用几何包含（内层起点 ≥ 外层起点且内层终点 ≤ 外层终点），与
/// `dedup_rotation_hits` 的旋转判定互不影响（本函数在其之后运行）。
pub(crate) fn dedup_nested_hits<Pat>(region2motif: Region2Motif<Pat>) -> Region2Motif<Pat>
where
    Pat: From<String> + Clone + Borrow<String> + Debug,
{
    let hits: Vec<_> = region2motif
        .value
        .into_iter()
        .map(|((start, end), pat)| {
            let period = pattern_motif(pat.borrow()).len();
            let copies = (end - start) / period;
            (start, end, copies, pat)
        })
        .collect();

    let n = hits.len();
    let mut dropped = vec![false; n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            // j 包含 i（区间唯一 ⇒ 必为严格包含）
            let j_contains_i = hits[j].0 <= hits[i].0 && hits[i].1 <= hits[j].1;
            if !j_contains_i {
                continue;
            }
            if hits[i].2 <= hits[j].2 {
                // 内层 copies ≤ 外层：保留外层，删内层
                dropped[i] = true;
            } else {
                // 内层 copies > 外层：仅保留内层，删外层
                dropped[j] = true;
            }
        }
    }

    let mut result = Region2Motif::default();
    for (i, (start, end, _, pat)) in hits.into_iter().enumerate() {
        if !dropped[i] {
            result.insert((start, end), pat);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    /// Feeds `dedup_rotation_hits` a set of hand-built annotations and returns
    /// what survived, sorted by start, so a test can spell out exactly which
    /// regions are kept. Patterns are `(motif)N` as the real finder emits them,
    /// with the copy count matching the span; the period is derived from the
    /// motif length, mirroring the pipeline.
    fn dedup_keep(entries: &[((usize, usize), &str)]) -> Vec<(usize, usize, String)> {
        let mut input: Region2Motif<Arc<String>> = Region2Motif::default();
        for ((start, end), pattern) in entries {
            input.insert((*start, *end), Arc::new(pattern.to_string()));
        }

        let mut kept: Vec<_> = dedup_rotation_hits(input)
            .value
            .into_iter()
            .map(|((start, end), pattern)| (start, end, pattern.to_string()))
            .collect();
        kept.sort();
        kept
    }

    #[test]
    fn test_dedup_2mer_rotation() {
        // 复现 STR27-1 场景：(AT)×5 与 (TA)×5 是同一 TR 的旋转，保留最左的 (AT)
        let kept = dedup_keep(&[((6, 16), "(AT)5"), ((7, 17), "(TA)5")]);
        assert_eq!(kept, vec![(6, 16, "(AT)5".to_string())]);
    }

    #[test]
    fn test_dedup_3mer_rotation() {
        // 周期 3 的三种旋转互为冗余，只保留起点最靠左的一条
        let kept = dedup_keep(&[
            ((0, 12), "(ATG)4"),
            ((1, 13), "(TGA)4"),
            ((2, 14), "(GAT)4"),
        ]);
        assert_eq!(kept, vec![(0, 12, "(ATG)4".to_string())]);
    }

    #[test]
    fn test_dedup_4mer_rotation() {
        // 周期 4 的四种旋转只保留一条
        let kept = dedup_keep(&[
            ((0, 12), "(ATGC)3"),
            ((1, 13), "(TGCA)3"),
            ((2, 14), "(GCAT)3"),
            ((3, 15), "(CATG)3"),
        ]);
        assert_eq!(kept, vec![(0, 12, "(ATGC)3".to_string())]);
    }

    #[test]
    fn test_dedup_same_period_non_overlap_kept() {
        // 同周期不重叠的两个不同 TR 都保留
        let kept = dedup_keep(&[((0, 6), "(AT)3"), ((20, 26), "(GT)3")]);
        assert_eq!(
            kept,
            vec![(0, 6, "(AT)3".to_string()), (20, 26, "(GT)3".to_string()),]
        );
    }

    #[test]
    fn test_dedup_boundary_sharing_distinct_trs_kept() {
        // 边界共享型相邻同周期 TR：shift=5 >= p=3，即使重叠也必须都保留
        // AAT×2 0-6 与 TGG×2 5-11（TGG 不是 AAT 的旋转）
        let kept = dedup_keep(&[((0, 6), "(AAT)2"), ((5, 11), "(TGG)2")]);
        assert_eq!(
            kept,
            vec![(0, 6, "(AAT)2".to_string()), (5, 11, "(TGG)2".to_string()),]
        );
    }

    #[test]
    fn test_dedup_cross_period_overlap_kept() {
        // 不同周期的重叠命中是真实的不同注释，保留
        let kept = dedup_keep(&[((0, 8), "(AT)4"), ((2, 8), "(ATG)2")]);
        assert_eq!(
            kept,
            vec![(0, 8, "(AT)4".to_string()), (2, 8, "(ATG)2".to_string()),]
        );
    }

    #[test]
    fn test_dedup_same_start_keep_longer() {
        // 同起点时保留区间更长（信息量更大）的一条；输入乱序也应正确
        let kept = dedup_keep(&[((1, 11), "(AT)5"), ((1, 13), "(TA)6")]);
        assert_eq!(kept, vec![(1, 13, "(TA)6".to_string())]);
    }

    #[test]
    fn test_dedup_unordered_input_and_mixed_periods() {
        // 混合周期 + 乱序输入：两个独立 TR 各自的旋转冗余均被消除
        let kept = dedup_keep(&[
            ((7, 13), "(TA)3"),
            ((40, 49), "(TGG)3"),
            ((6, 12), "(AT)3"),
            ((41, 50), "(GGT)3"),
            ((60, 65), "(A)5"),
        ]);
        assert_eq!(
            kept,
            vec![
                (6, 12, "(AT)3".to_string()),
                (40, 49, "(TGG)3".to_string()),
                (60, 65, "(A)5".to_string()),
            ]
        );
    }

    #[test]
    fn test_shift_ge_period_kept_even_if_overlapping() {
        // shift >= p 的同周期命中是真实的不同 TR，即使重叠也保留；
        // 同起点 shift=0 触发防御性 tie-break，只留更长的一条。
        let kept = dedup_keep(&[
            ((0, 16), "(AT)8"),
            ((0, 6), "(AT)3"),
            ((5, 15), "(TA)5"),
            ((4, 12), "(ATAT)2"),
        ]);
        assert_eq!(
            kept,
            vec![
                (0, 16, "(AT)8".to_string()),
                (4, 12, "(ATAT)2".to_string()),
                (5, 15, "(TA)5".to_string()),
            ]
        );
    }

    #[test]
    fn test_touching_annotations_are_kept() {
        // 相邻（不重叠）的同周期命中 shift >= p，全部保留
        let kept = dedup_keep(&[((0, 6), "(A)6"), ((6, 16), "(C)10")]);
        assert_eq!(
            kept,
            vec![(0, 6, "(A)6".to_string()), (6, 16, "(C)10".to_string()),]
        );

        // 一条首尾相接的同聚物链
        let kept = dedup_keep(&[((0, 10), "(A)10"), ((10, 25), "(C)15"), ((25, 35), "(G)10")]);
        assert_eq!(
            kept,
            vec![
                (0, 10, "(A)10".to_string()),
                (10, 25, "(C)15".to_string()),
                (25, 35, "(G)10".to_string()),
            ]
        );
    }

    /// Feeds `dedup_nested_hits` a set of hand-built annotations and returns
    /// what survived, sorted by start, mirroring `dedup_keep` for rotation
    /// dedup. Patterns are `(motif)N`; copies are derived as (end-start)/period,
    /// as the real finder emits them.
    fn nested_keep(entries: &[((usize, usize), &str)]) -> Vec<(usize, usize, String)> {
        let mut input: Region2Motif<Arc<String>> = Region2Motif::default();
        for ((start, end), pattern) in entries {
            input.insert((*start, *end), Arc::new(pattern.to_string()));
        }

        let mut kept: Vec<_> = dedup_nested_hits(input)
            .value
            .into_iter()
            .map(|((start, end), pattern)| (start, end, pattern.to_string()))
            .collect();
        kept.sort();
        kept
    }

    #[test]
    fn test_nested_hp_inside_outer_dropped() {
        // (GAAA)3 内部每个单元的 AAA 产出一条 (A)3，copies 3 ≤ 外层 3：删内层留外层
        let kept = nested_keep(&[
            ((0, 12), "(GAAA)3"),
            ((1, 4), "(A)3"),
            ((5, 8), "(A)3"),
            ((9, 12), "(A)3"),
        ]);
        assert_eq!(kept, vec![(0, 12, "(GAAA)3".to_string())]);
    }

    #[test]
    fn test_nested_copies_compare_across_periods() {
        // copies 按 (end-start)/period 计算：外层 (GAAA)13 = 13，内层 (A)3 = 3
        let kept = nested_keep(&[((0, 52), "(GAAA)13"), ((1, 4), "(A)3"), ((49, 52), "(A)3")]);
        assert_eq!(kept, vec![(0, 52, "(GAAA)13".to_string())]);
    }

    #[test]
    fn test_nested_equal_copies_keeps_outer() {
        // copies 相等（如 (CCCT)3 内的 (C)3）：保留外层
        let kept = nested_keep(&[((0, 12), "(CCCT)3"), ((4, 7), "(C)3"), ((8, 11), "(C)3")]);
        assert_eq!(kept, vec![(0, 12, "(CCCT)3".to_string())]);
    }

    #[test]
    fn test_nested_inner_more_copies_drops_outer() {
        // (TGGGG)3 每单元含 GGGG：内层 (G)4 copies 4 > 外层 3 → 删外层，仅留内层
        let kept = nested_keep(&[
            ((0, 15), "(TGGGG)3"),
            ((1, 5), "(G)4"),
            ((6, 10), "(G)4"),
            ((11, 15), "(G)4"),
        ]);
        assert_eq!(
            kept,
            vec![
                (1, 5, "(G)4".to_string()),
                (6, 10, "(G)4".to_string()),
                (11, 15, "(G)4".to_string()),
            ]
        );
    }

    #[test]
    fn test_nested_partial_overlap_untouched() {
        // STR-109-2 真实形态：首单元 CCC 与前导 CC 连成 (C)5，与 (CCCT)3 部分重叠
        // （非包含），必须原样保留；完全嵌套的 (C)3 被删除——问题二的边界重叠
        // 不受嵌套去重影响的回归证明
        let kept = nested_keep(&[
            ((257, 262), "(C)5"),
            ((259, 271), "(CCCT)3"),
            ((263, 266), "(C)3"),
            ((267, 270), "(C)3"),
        ]);
        assert_eq!(
            kept,
            vec![
                (257, 262, "(C)5".to_string()),
                (259, 271, "(CCCT)3".to_string()),
            ]
        );
    }
}
