//! TR 查找的裸 candidate 收尾管线：物化 + 去重。
//!
//! 架构：扫描层（`kmer` 模块）只产出 `(start, end, motif)` 裸 candidate，
//! 不做任何去重或物化；`finalize_hits` 统一完成 `(motif)N` 格式化、
//! match_patterns 内联缓存、写入 `Region2Motif`、旋转去重与可选嵌套去重。

use std::{collections::HashMap, sync::Arc};

use crate::region::Region2Motif;
use crate::{dedup_nested_hits, dedup_rotation_hits};

/// 裸 candidate：查找路径的统一中间产物，`(start, end, motif)`。
pub(crate) type RawHits = Vec<(usize, usize, String)>;

/// 统一收尾管线（接替原 `record_hit`）：
/// 物化（`(motif)N` 格式化 + match_patterns 内联缓存）→ 旋转去重 →
/// 可选嵌套去重。
///
/// 写入不变量（debug_assert）：同区间旧值若存在，必与新 pattern 相同。
/// 依据 Fine–Wilf 定理：primitive motif 且 min_repeats ≥ 2 时，同 span
/// 不同 motif 的碰撞不可能发生——span ≥ 2·max(p,q) ≥ p+q > p+q−gcd(p,q)
/// 强制公共周期 ⇒ 短周期一方 motif 非 primitive，矛盾。同 pattern 的重复
/// 写入覆盖的是同一缓存值（内联），行为等价于跳过。
pub(crate) fn finalize_hits(
    hits: RawHits,
    match_patterns: &mut HashMap<String, Arc<String>>,
    dedup_nested: bool,
) -> Region2Motif<Arc<String>> {
    let mut region2motif = Region2Motif::default();
    for (start, end, motif) in hits {
        let match_pat = format!("({}){}", motif, (end - start) / motif.len());
        let pat = match_patterns
            .entry(match_pat.clone())
            .or_insert_with(|| match_pat.clone().into());
        let prev = region2motif.insert((start, end), pat.clone());
        debug_assert!(
            prev.as_ref().is_none_or(|p| p.as_str() == match_pat),
            "same-span hits with different primitive motifs at {start}..{end}"
        );
    }

    let deduped = dedup_rotation_hits(region2motif);
    if dedup_nested {
        dedup_nested_hits(deduped)
    } else {
        deduped
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::unit_hits;
    use std::sync::Arc;

    /// 多序列查找：逐序列扫描 + 共享内联缓存收尾（镜像 `TrFinder` 的
    /// `find_seqs`）。
    fn find_all(
        units: &[(u8, u8)],
        seqs: &HashMap<String, String>,
        dedup_nested: bool,
    ) -> HashMap<String, Region2Motif<Arc<String>>> {
        let mut match_patterns = HashMap::new();
        seqs.iter()
            .map(|(seq_name, seq)| {
                let hits = unit_hits(seq, units);
                (
                    seq_name.clone(),
                    finalize_hits(hits, &mut match_patterns, dedup_nested),
                )
            })
            .collect()
    }

    #[test]
    fn test_rotation_dedup_pipeline() {
        let units = &[(1, 3), (2, 3), (3, 3), (4, 3)];

        // A 46 bp pure-AT run only yields (AT)[0,46) and its rotation
        // (TA)[1,45) — ATAT/TATA are filtered out by the primitive check,
        // and ATA/AAT chains break (their adjacent end positions differ by
        // 2 != 3). Rotation dedup: (TA) is dropped (shift < p).
        let mut seqs = HashMap::new();
        seqs.insert("pure_at".to_string(), "AT".repeat(23));
        let res = find_all(units, &seqs, false);
        let mut kept: Vec<_> = res["pure_at"]
            .value
            .iter()
            .map(|((start, end), pat)| (*start, *end, pat.to_string()))
            .collect();
        kept.sort();
        assert_eq!(kept, vec![(0, 46, "(AT)23".to_string())]);

        // A 13 bp alternating run is (TA)[0,12) + (AT)[1,13): rotation dups,
        // only the leftmost stays. Cross-period overlap behaviour is covered
        // by test_dedup_cross_period_overlap_kept (motif mode).
        let mut seqs = HashMap::new();
        seqs.insert("alt".to_string(), "TATATATATATAT".to_string());
        let res = find_all(units, &seqs, false);
        let mut kept: Vec<_> = res["alt"]
            .value
            .iter()
            .map(|((start, end), _)| (*start, *end))
            .collect();
        kept.sort();
        assert_eq!(kept, vec![(0, 12)]);
    }

    #[test]
    fn test_pipeline_nested_flag() {
        let units = &[(1, 3), (4, 3)];

        // GAAAGAAAGAAAGAAA：unit-4 旋转去重后剩 (GAAA)4 [0,16)，
        // 外加 4 条嵌套的 (A)3。flag=false 保留全部 5 条，flag=true 只留外层。
        let mut seqs = HashMap::new();
        seqs.insert("gaaa".to_string(), "GAAAGAAAGAAAGAAA".to_string());

        let res = find_all(units, &seqs, false);
        assert_eq!(res["gaaa"].value.len(), 5);

        let res = find_all(units, &seqs, true);
        let mut kept: Vec<_> = res["gaaa"]
            .value
            .iter()
            .map(|((start, end), pat)| (*start, *end, pat.to_string()))
            .collect();
        kept.sort();
        assert_eq!(kept, vec![(0, 16, "(GAAA)4".to_string())]);
    }

    #[test]
    fn test_adjacent_trs_survive_the_full_pipeline() {
        let units = &[(1, 3), (2, 3), (3, 3), (4, 3)];

        // Three homopolymer runs with no filler between them: (A)6|(C)10|(T)5.
        let mut seqs = HashMap::new();
        seqs.insert(
            "abutting_runs".to_string(),
            format!("{}{}{}", "A".repeat(6), "C".repeat(10), "T".repeat(5)),
        );
        let res = find_all(units, &seqs, false);

        let mut kept: Vec<_> = res["abutting_runs"]
            .value
            .iter()
            .map(|((start, end), pattern)| (*start, *end, pattern.to_string()))
            .collect();
        kept.sort();
        assert_eq!(
            kept,
            vec![
                (0, 6, "(A)6".to_string()),
                (6, 16, "(C)10".to_string()),
                (16, 21, "(T)5".to_string()),
            ]
        );
    }

    #[test]
    fn test_finalize_hits_materializes_and_dedups() {
        // 裸 candidate 物化 + Arc 内联 + 旋转去重的端到端行为
        let mut match_patterns = HashMap::new();
        let hits: RawHits = vec![
            (0, 12, "AT".to_string()),
            (1, 13, "TA".to_string()), // 同周期旋转冗余，应被丢弃
            (20, 32, "AT".to_string()),
        ];
        let res = finalize_hits(hits, &mut match_patterns, false);
        let mut kept: Vec<_> = res
            .iter()
            .map(|(&(s, e), p)| (s, e, p.to_string()))
            .collect();
        kept.sort();
        assert_eq!(
            kept,
            vec![(0, 12, "(AT)6".to_string()), (20, 32, "(AT)6".to_string()),]
        );

        // 内联缓存：相同 pattern 的 Arc 指针共享
        let v1 = res.get(&(0, 12)).unwrap();
        let v2 = res.get(&(20, 32)).unwrap();
        assert!(Arc::as_ptr(v1) == Arc::as_ptr(v2));
    }

    #[test]
    #[should_panic(expected = "same-span")]
    fn test_finalize_hits_rejects_same_span_different_motif() {
        // 破坏 primitive 前置：同区间不同 motif 的碰撞应由写入不变量捕获
        // （ATAT 是 AT 的串联重复，正常路径下 primitive 过滤已排除）
        let mut match_patterns: HashMap<String, Arc<String>> = HashMap::new();
        let hits: RawHits = vec![(0, 16, "AT".to_string()), (0, 16, "ATAT".to_string())];
        let _ = finalize_hits(hits, &mut match_patterns, false);
    }
}
