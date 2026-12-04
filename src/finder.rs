//! 正则路径的 TR 查找：逐 motif 正则扫描序列并记录命中
//! （`--algorithm regex`，结果对比用）。

use regex::Regex;
use std::{borrow::Borrow, collections::HashMap, fmt::Debug, hash::Hash};

use crate::dedup::{dedup_nested_hits, dedup_rotation_hits};
use crate::region::Region2Motif;

/// 将一条命中按 `(motif)N` 格式写入 match_patterns（内联缓存）与
/// region2motif（同区间已存在时跳过）。正则与 kmer 两条查找路径共用。
pub(crate) fn record_hit<Pat>(
    region2motif: &mut Region2Motif<Pat>,
    match_patterns: &mut HashMap<String, Pat>,
    start: usize,
    end: usize,
    motif: &str,
) where
    Pat: From<String> + Clone + Debug,
{
    let match_pat = format!("({}){}", motif, (end - start) / motif.len());
    let pat = match_patterns
        .entry(match_pat.clone())
        .or_insert_with(|| match_pat.clone().into());
    if !region2motif.contains_key(&(start, end)) {
        region2motif.insert((start, end), pat.clone());
    }
}

pub fn hp_tr_finder<RegK, Pat>(
    regs: &HashMap<RegK, Regex>,
    seq: &str,
    region2motif: &mut Region2Motif<Pat>,
    match_patterns: &mut HashMap<String, Pat>,
) where
    RegK: std::borrow::Borrow<String>,
    Pat: From<String> + Clone + Debug,
{
    for (motif, reg) in regs {
        for m in reg.find_iter(seq) {
            record_hit(region2motif, match_patterns, m.start(), m.end(), motif.borrow());
        }
    }

    // regions
}

pub fn single_seq_hp_tr_finder<RegK, MotifT>(
    all_regs: &[HashMap<RegK, Regex>],
    match_patterns: &mut HashMap<String, MotifT>,
    seq: &str,
    dedup_nested: bool,
) -> Region2Motif<MotifT>
where
    RegK: std::borrow::Borrow<String>,
    MotifT: From<String> + Clone + Borrow<String> + Debug,
{
    let mut region2motif = Region2Motif::default();
    all_regs.iter().for_each(|regs| {
        hp_tr_finder(regs, seq, &mut region2motif, match_patterns);
    });

    let deduped = dedup_rotation_hits(region2motif);
    if dedup_nested {
        dedup_nested_hits(deduped)
    } else {
        deduped
    }
}

pub fn all_seq_hp_tr_finder<RegK, SeqK, SeqV, MotifT>(
    all_regs: &[HashMap<RegK, Regex>],
    seqs: &HashMap<SeqK, SeqV>,
    dedup_nested: bool,
) -> HashMap<SeqK, Region2Motif<MotifT>>
where
    RegK: std::borrow::Borrow<String>,
    SeqK: Clone + Eq + Hash,
    SeqV: std::borrow::Borrow<String>,
    MotifT: From<String> + Clone + Borrow<String> + Debug,
{
    let mut match_patterns = HashMap::new();

    seqs.iter()
        .map(|(seq_name, seq)| {
            let region2motif =
                single_seq_hp_tr_finder(all_regs, &mut match_patterns, seq.borrow(), dedup_nested);

            (seq_name.clone(), region2motif)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::motif::UnitAndRepeats;
    use std::{collections::HashMap, sync::Arc};

    #[test]
    fn test_tr_finder() {
        let all_regs = vec![
            UnitAndRepeats::new(1, 3).build_finder_regrex(),
            UnitAndRepeats::new(2, 3).build_finder_regrex(),
            UnitAndRepeats::new(3, 3).build_finder_regrex(),
            UnitAndRepeats::new(4, 3).build_finder_regrex(),
        ];

        let mut seqs = HashMap::new();
        seqs.insert("seq1".to_string(), "ACGTACGTAAACGT".to_string());
        seqs.insert("seq2".to_string(), "ACACACCCGCGCG".to_string());
        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, false);
        println!("{res:?}");

        res.iter().for_each(|(_key, value)| {
            let mut result = value.flatten().into_iter().collect::<Vec<_>>();
            result.sort_by_key(|v| v.0);
            println!("{:?}", result);
        });
    }

    #[test]
    fn test_rotation_dedup_pipeline() {
        let all_regs = vec![
            UnitAndRepeats::new(1, 3).build_finder_regrex(),
            UnitAndRepeats::new(2, 3).build_finder_regrex(),
            UnitAndRepeats::new(3, 3).build_finder_regrex(),
            UnitAndRepeats::new(4, 3).build_finder_regrex(),
        ];

        // A 46 bp pure-AT run only yields (AT)[0,46) and its rotation
        // (TA)[1,45) — (ATAT)/(TATA) regexes no longer exist after the
        // primitive filter, and (ATA)/... never match a pure AT repeat
        // (their 2nd repeat unit is TAT). v2: (TA) is dropped (shift < p).
        let mut seqs = HashMap::new();
        seqs.insert("pure_at".to_string(), "AT".repeat(23));
        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, false);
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
        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, false);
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
        let all_regs = vec![
            UnitAndRepeats::new(1, 3).build_finder_regrex(),
            UnitAndRepeats::new(4, 3).build_finder_regrex(),
        ];

        // GAAAGAAAGAAAGAAA：unit-4 旋转去重后剩 (GAAA)4 [0,16)，
        // 外加 4 条嵌套的 (A)3。flag=false 保留全部 5 条，flag=true 只留外层。
        let mut seqs = HashMap::new();
        seqs.insert("gaaa".to_string(), "GAAAGAAAGAAAGAAA".to_string());

        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, false);
        assert_eq!(res["gaaa"].value.len(), 5);

        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, true);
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
        let all_regs = vec![
            UnitAndRepeats::new(1, 3).build_finder_regrex(),
            UnitAndRepeats::new(2, 3).build_finder_regrex(),
            UnitAndRepeats::new(3, 3).build_finder_regrex(),
            UnitAndRepeats::new(4, 3).build_finder_regrex(),
        ];

        // Three homopolymer runs with no filler between them: (A)6|(C)10|(T)5.
        let mut seqs = HashMap::new();
        seqs.insert(
            "abutting_runs".to_string(),
            format!("{}{}{}", "A".repeat(6), "C".repeat(10), "T".repeat(5)),
        );
        let res: HashMap<String, Region2Motif<Arc<String>>> =
            all_seq_hp_tr_finder(&all_regs, &seqs, false);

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
}
