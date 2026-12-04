//! k-mer 位置列表实现的 TR 查找（`--algorithm kmer`，默认算法）。
//!
//! 设计（用户给定）：每个 k-mer 维护一个结束位置升序列表；列表中相邻结束
//! 位置差 == k 即表示该 k-mer 作为重复单元连续出现（pure SSR），连续段
//! （链）长度 ≥ min_repeats 即产出命中 `(first_end - k, last_end)`。
//!
//! 约定：
//! - 仅匹配大写 ACGT（与正则路径的字符级匹配语义一致，N/小写天然断链）；
//! - 仅处理 primitive k-mer（复用 `is_primitive_motif`，镜像正则路径的
//!   `generate_motifs` 过滤），避免 ATAT 等 4-mer 与 2-mer 重复报告；
//! - 命中写入 `(motif)N` 标注后复用 `dedup` 模块的旋转/嵌套去重管线，输出零改动。

use std::{collections::HashMap, hash::Hash, sync::Arc};

use crate::{
    dedup_nested_hits, dedup_rotation_hits, is_primitive_motif, record_hit, Region2Motif,
};

/// k-mer 查找规格：unit 模式为 (k, min_repeats) 列表（k 限 1..=6）；
/// motif 模式为化简后的 (motif, min_repeats) 列表。
#[derive(Debug)]
pub enum KmerSpec {
    Units(Vec<(u8, u8)>),
    Motifs(Vec<(String, usize)>),
}

/// unit 模式支持的最大 k
pub const MAX_UNIT: u8 = 6;

const BASE_CHARS: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// 大写 ACGT -> base-4 码；其余（N、小写、其他 IUPAC）一律非法，作为断链点
fn base_code(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// base-4 码（高位在前）还原为 motif 字符串
fn decode_code(mut code: u32, k: usize) -> String {
    let mut bytes = vec![0u8; k];
    for i in (0..k).rev() {
        bytes[i] = BASE_CHARS[(code & 3) as usize];
        code >>= 2;
    }
    String::from_utf8(bytes).expect("base-4 code decodes to ASCII")
}

/// 链式判定：positions 升序，相邻差 == k 延续链，否则断链；
/// 链长 ≥ min_repeats 产出 (start, end) = (first_end - k, last_end)。
/// copies = (end - start) / k == 链长，由调用方按 (motif)N 格式化。
///
/// 非重叠语义：同一 motif 的链可能互相重叠（如 TTCTTCTTTCTTCC 中
/// TTCT 的两条链 [349,357) 与 [356,364)），保留最左链、丢弃与其重叠的
/// 后续链——镜像 regex `find_iter` 的非重叠扫描（上次匹配 [s,e) 后从 e
/// 继续，起点 < e 的匹配不再产生）。跨 motif 的重叠不受影响，与正则路径
/// 各 motif 独立扫描一致。
fn chain_hits(positions: &[u32], k: usize, min_repeats: usize) -> Vec<(usize, usize)> {
    let mut hits = Vec::new();
    let mut run_start = 0usize;
    for i in 1..=positions.len() {
        let broken = i == positions.len() || positions[i] - positions[i - 1] != k as u32;
        if broken {
            if i - run_start >= min_repeats {
                let start = positions[run_start] as usize - k;
                let end = positions[i - 1] as usize;
                if hits.last().is_none_or(|&(_, last_end)| start >= last_end) {
                    hits.push((start, end));
                }
            }
            run_start = i;
        }
    }
    hits
}

/// unit 模式命中提取：对每个 k 一次线性扫描，滚动 base-4 编码并按 k-mer 码
/// 分桶收集结束位置，随后仅对 primitive k-mer 做链式判定。
fn unit_hits(seq: &str, units: &[(u8, u8)]) -> Vec<(usize, usize, String)> {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    let mut hits = Vec::new();

    for &(k, min_repeats) in units {
        let kb = k as usize;
        if kb == 0 || kb > MAX_UNIT as usize || n < kb {
            continue;
        }
        let mask = (1u32 << (2 * kb)) - 1;
        let mut buckets: Vec<Vec<u32>> = vec![Vec::new(); 1usize << (2 * kb)];
        let mut code = 0u32;
        let mut valid_run = 0u32; // 以当前位置结尾的连续合法碱基长度

        for (i, &b) in bytes.iter().enumerate() {
            match base_code(b) {
                Some(c) => {
                    code = ((code << 2) | c) & mask;
                    valid_run += 1;
                }
                None => valid_run = 0,
            }
            // 结束位置 i+1 对应窗口 [i+1-kb, i+1)；valid_run >= kb 保证 code
            // 恰为该窗口的编码（中间的非法碱基已使 valid_run 归零）
            if i + 1 >= kb && valid_run >= kb as u32 {
                buckets[code as usize].push((i + 1) as u32);
            }
        }

        for (code, positions) in buckets.into_iter().enumerate() {
            // 链长不超过位置总数，总数不足可直接跳过
            if positions.len() < min_repeats as usize {
                continue;
            }
            let motif = decode_code(code as u32, kb);
            if !is_primitive_motif(&motif) {
                continue;
            }
            for (s, e) in chain_hits(&positions, kb, min_repeats as usize) {
                hits.push((s, e, motif.clone()));
            }
        }
    }

    hits
}

/// motif 模式命中提取：对每个指定 motif 直接逐窗口精确比较收集结束位置
/// （不做 base-4 全编码），共用链式判定。motif 长度不限（1-6 限制仅作用于
/// unit 模式）。
fn motif_hits(seq: &str, motifs: &[(String, usize)]) -> Vec<(usize, usize, String)> {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    let mut hits = Vec::new();

    for (motif, min_repeats) in motifs {
        let mb = motif.as_bytes();
        let k = mb.len();
        if k == 0 || n < k {
            continue;
        }
        let mut positions = Vec::new();
        for i in 0..=n - k {
            if &bytes[i..i + k] == mb {
                positions.push((i + k) as u32);
            }
        }
        for (s, e) in chain_hits(&positions, k, *min_repeats) {
            hits.push((s, e, motif.clone()));
        }
    }

    hits
}

/// 单条序列 k-mer 查找：命中写入 `(motif)N` 标注（match_patterns 内联缓存 +
/// Region2Motif），再依次旋转/嵌套去重，与正则路径管线同构。
pub fn single_seq_kmer_finder(
    spec: &KmerSpec,
    match_patterns: &mut HashMap<String, Arc<String>>,
    seq: &str,
    dedup_nested: bool,
) -> Region2Motif<Arc<String>> {
    let hits = match spec {
        KmerSpec::Units(units) => unit_hits(seq, units),
        KmerSpec::Motifs(motifs) => motif_hits(seq, motifs),
    };

    let mut region2motif = Region2Motif::default();
    for (start, end, motif) in hits {
        record_hit(&mut region2motif, match_patterns, start, end, &motif);
    }

    let deduped = dedup_rotation_hits(region2motif);
    if dedup_nested {
        dedup_nested_hits(deduped)
    } else {
        deduped
    }
}

/// 多条序列 k-mer 查找，签名与 `all_seq_hp_tr_finder` 对齐。
pub fn all_seq_kmer_finder<SeqK, SeqV>(
    spec: &KmerSpec,
    seqs: &HashMap<SeqK, SeqV>,
    dedup_nested: bool,
) -> HashMap<SeqK, Region2Motif<Arc<String>>>
where
    SeqK: Clone + Eq + Hash,
    SeqV: std::borrow::Borrow<String>,
{
    let mut match_patterns = HashMap::new();
    seqs.iter()
        .map(|(seq_name, seq)| {
            let region2motif =
                single_seq_kmer_finder(spec, &mut match_patterns, seq.borrow(), dedup_nested);
            (seq_name.clone(), region2motif)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_base_code_and_decode() {
        // N、小写、其他 IUPAC 字符非法
        assert!(base_code(b'N').is_none());
        assert!(base_code(b'a').is_none());
        assert_eq!(base_code(b'A'), Some(0));

        assert_eq!(decode_code(0b00_01_10_11, 4), "ACGT");
        assert_eq!(decode_code(0b11_11, 2), "TT");
    }

    #[test]
    fn test_chain_hits_basic() {
        // (AT)3：结束位置 2,4,6 连成链长 3
        assert_eq!(chain_hits(&[2, 4, 6], 2, 3), vec![(0, 6)]);
        // 链长不足 min_repeats 不产出
        assert_eq!(chain_hits(&[2, 4], 2, 3), vec![]);
        // gap != k 断链：两条独立命中
        assert_eq!(chain_hits(&[2, 4, 9, 11, 13], 2, 2), vec![(0, 4), (7, 13)]);
        // 单元素链长度 1
        assert_eq!(chain_hits(&[5], 1, 1), vec![(4, 5)]);
        // 空列表
        assert_eq!(chain_hits(&[], 3, 1), vec![]);
    }

    #[test]
    fn test_chain_hits_homopolymer_run() {
        // A run [2,7)：1-mer A 结束位置 3..=7，gap 全为 1
        assert_eq!(chain_hits(&[3, 4, 5, 6, 7], 1, 3), vec![(2, 7)]);
    }

    #[test]
    fn test_chain_hits_drops_overlapping_same_motif_chains() {
        // TTCTTCTTTCTTCC（复现 STR29 真实形态）：TTCT 结束位置 353,357,360,364
        // 形成两条重叠链 [349,357) 与 [356,364)，镜像正则非重叠扫描只留最左
        let positions = [353, 357, 360, 364];
        assert_eq!(chain_hits(&positions, 4, 2), vec![(349, 357)]);

        // 相接（不重叠）的链都保留
        let positions = [2, 4, 6, 8];
        assert_eq!(chain_hits(&positions, 2, 2), vec![(0, 8)]);
        let positions = [2, 4, 7, 9];
        assert_eq!(chain_hits(&positions, 2, 2), vec![(0, 4), (5, 9)]);
    }

    #[test]
    fn test_unit_hits_pure_repeat() {
        // 纯 AT 重复：unit_hits 是去重前结果，AT 与旋转 TA 都产出，由去重管线消除
        let hits = unit_hits(&"AT".repeat(5), &[(2, 3)]);
        let mut got: Vec<_> = hits.into_iter().map(|(s, e, _)| (s, e)).collect();
        got.sort();
        assert_eq!(got, vec![(0, 10), (1, 9)]);

        // 带前导：GATATAT 的 AT 命中 [1,7)，TA 旋转命中 [2,6)（去重前都产出）
        let hits = unit_hits("GATATAT", &[(2, 2)]);
        let mut got: Vec<_> = hits.into_iter().map(|(s, e, _)| (s, e)).collect();
        got.sort();
        assert_eq!(got, vec![(1, 7), (2, 6)]);
    }

    #[test]
    fn test_unit_hits_homopolymer() {
        let hits = unit_hits("NNNAAACCC", &[(1, 3)]);
        let mut got: Vec<_> = hits.into_iter().map(|(s, e, _)| (s, e)).collect();
        got.sort();
        assert_eq!(got, vec![(3, 6), (6, 9)]);
    }

    #[test]
    fn test_unit_hits_skips_non_primitive() {
        // ATATATAT 中 4-mer ATAT 不应产出（primitive 过滤），只有 2-mer AT
        let hits4 = unit_hits("ATATATAT", &[(4, 2)]);
        assert!(hits4.is_empty(), "{hits4:?}");

        let hits2 = unit_hits("ATATATAT", &[(2, 2)]);
        let mut got: Vec<_> = hits2.into_iter().map(|(s, e, _)| (s, e)).collect();
        got.sort();
        assert_eq!(got, vec![(0, 8), (1, 7)]);
    }

    #[test]
    fn test_unit_hits_n_breaks_chain() {
        // N 断链：两段独立的 AT 重复
        let hits = unit_hits("ATATNNATAT", &[(2, 2)]);
        assert_eq!(
            hits,
            vec![(0, 4, "AT".to_string()), (6, 10, "AT".to_string())]
        );
    }

    #[test]
    fn test_unit_hits_lowercase_ignored() {
        // 小写不参与（与正则大小写敏感语义一致）
        assert!(unit_hits("atatatat", &[(2, 2)]).is_empty());
    }

    #[test]
    fn test_unit_hits_min_repeats_boundary() {
        // 恰好 min_repeats 个单元命中，少一个不命中
        assert_eq!(unit_hits("ACAC", &[(2, 2)]), vec![(0, 4, "AC".to_string())]);
        assert!(unit_hits("AC", &[(2, 2)]).is_empty());
    }

    #[test]
    fn test_unit_hits_period_non_dividing_motif() {
        // ACGAC（周期 3 不整除 5，primitive）：纯串联时 gap 恒为 5，链式判定覆盖
        let seq = "ACGAC".repeat(3);
        let hits = unit_hits(&seq, &[(5, 3)]);
        assert_eq!(hits, vec![(0, 15, "ACGAC".to_string())]);
    }

    #[test]
    fn test_unit_hits_adjacent_homopolymers() {
        let seq = format!("{}{}{}", "A".repeat(6), "C".repeat(10), "T".repeat(5));
        let hits = unit_hits(&seq, &[(1, 3)]);
        let mut got: Vec<_> = hits.into_iter().map(|(s, e, _)| (s, e)).collect();
        got.sort();
        assert_eq!(got, vec![(0, 6), (6, 16), (16, 21)]);
    }

    #[test]
    fn test_motif_hits_direct_scan() {
        // 化简后的 motif 直接扫描：GTGT 已在 CLI 层化简为 GT，此处验证扫描本身
        let hits = motif_hits("GTGTGTGT", &[("GT".to_string(), 4)]);
        assert_eq!(hits, vec![(0, 8, "GT".to_string())]);

        // 任意长度 motif（不受 1-6 限制）
        let hits = motif_hits("ACGTACGTACGT", &[("ACGT".to_string(), 3)]);
        assert_eq!(hits, vec![(0, 12, "ACGT".to_string())]);

        // 长度超出序列：不命中
        assert!(motif_hits("AC", &[("ACGT".to_string(), 1)]).is_empty());
    }

    #[test]
    fn test_single_seq_kmer_finder_pipeline() {
        // 与 finder 模块的正则管线场景对齐：纯 AT 旋转去重后只留一条
        let spec = KmerSpec::Units(vec![(2, 3)]);
        let mut match_patterns = HashMap::new();
        let res = single_seq_kmer_finder(&spec, &mut match_patterns, &"AT".repeat(23), false);
        assert_eq!(
            res.value.get(&(0, 46)).map(|s| s.as_str()),
            Some("(AT)23")
        );

        // GAAA + 嵌套同聚物：dedup_nested 开关行为
        let spec = KmerSpec::Units(vec![(1, 3), (4, 3)]);
        let mut match_patterns = HashMap::new();
        let res = single_seq_kmer_finder(&spec, &mut match_patterns, "GAAAGAAAGAAAGAAA", false);
        assert_eq!(res.value.len(), 5);

        let mut match_patterns = HashMap::new();
        let res = single_seq_kmer_finder(&spec, &mut match_patterns, "GAAAGAAAGAAAGAAA", true);
        assert_eq!(
            res.value.get(&(0, 16)).map(|s| s.as_str()),
            Some("(GAAA)4")
        );
    }

    #[test]
    fn test_motif_mode_pipeline_with_rotation_dedup() {
        // TATATATATATAT：TA 六个拷贝 [0,12)，AT 旋转 [1,13)，去重留最左的 (TA)6
        let spec = KmerSpec::Motifs(vec![("AT".to_string(), 3), ("TA".to_string(), 3)]);
        let mut match_patterns = HashMap::new();
        let res = single_seq_kmer_finder(&spec, &mut match_patterns, "TATATATATATAT", false);
        assert_eq!(res.value.len(), 1);
        assert_eq!(res.value.get(&(0, 12)).map(|s| s.as_str()), Some("(TA)6"));
    }
}
