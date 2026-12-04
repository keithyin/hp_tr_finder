//! Motif 生成与化简：枚举最简（primitive）motif、构建查找正则，
//! 以及 motif 的最简形式化简工具。

use regex::Regex;
use std::collections::HashMap;

static BASES: [u8; 4] = *b"ACGT";

pub struct UnitAndRepeats {
    unit_size: u8,
    min_repeats: u8,
}

impl UnitAndRepeats {
    pub fn new(unit_size: u8, min_repeats: u8) -> Self {
        Self {
            unit_size,
            min_repeats,
        }
    }

    pub fn build_finder_regrex(&self) -> HashMap<String, Regex> {
        let motifs = generate_motifs(self.unit_size);
        motifs
            .into_iter()
            .map(|motif| {
                let regex_str = format!("({}){{{},}}", motif, self.min_repeats);
                let reg = Regex::new(&regex_str).unwrap();
                (motif, reg)
            })
            .collect()
    }
}

fn generate_motifs(unit_size: u8) -> Vec<String> {
    let mut tracer = vec![];
    let mut motifs = vec![];
    generate_motif_core(unit_size as usize, &mut tracer, &mut motifs);
    motifs
}

fn generate_motif_core(remain_base_num: usize, tracer: &mut Vec<u8>, result: &mut Vec<String>) {
    if remain_base_num == 0 {
        let motif = String::from_utf8(tracer.clone()).unwrap();
        // 过滤非最简（non-primitive）motif：本身是更短单位串联重复的 motif
        // （含同聚物，如 AAAA、GTGT），避免同一 TR 被长短 unit 重复报告
        if tracer.len() > 1 && !is_primitive_motif(&motif) {
            return;
        }
        result.push(motif);
        return;
    }

    for cur_base in BASES {
        tracer.push(cur_base);
        generate_motif_core(remain_base_num - 1, tracer, result);
        tracer.pop();
    }
}

/// motif 是最简（primitive）当且仅当它不是任何更短前缀的串联重复。
/// 例如 AAAA（周期 1）、GTGT（周期 2）都是非最简，ACGT、ACGAC 是最简
/// （后者周期 3 不整除长度 5，不得误过滤）。
pub fn is_primitive_motif(motif: &str) -> bool {
    let bytes = motif.as_bytes();
    let n = bytes.len();
    (1..n).all(|d| {
        if !n.is_multiple_of(d) {
            return true;
        }
        (d..n).any(|i| bytes[i] != bytes[i % d])
    })
}

/// 返回 motif 的最小重复周期及拷贝数。GTGT -> (GT, 2)，GT -> (GT, 1)，
/// ACGAC 无整除周期 -> (ACGAC, 1)。空 motif 返回 ("", 1)（调用方应自行拒绝空
/// motif；此处的兜底只保证不会除零 panic）。
pub fn simplify_motif(motif: &str) -> (String, usize) {
    let bytes = motif.as_bytes();
    let n = bytes.len();
    if n == 0 {
        return (String::new(), 1);
    }
    let period = (1..=n)
        .find(|&d| n.is_multiple_of(d) && (d..n).all(|i| bytes[i] == bytes[i % d]))
        .unwrap_or(n);
    (motif[..period].to_string(), n / period)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_generate_motifs() {
        let motifs = generate_motifs(2);
        assert_eq!(
            motifs,
            vec![
                "AC", "AG", "AT", "CA", "CG", "CT", "GA", "GC", "GT", "TA", "TC", "TG"
            ]
        );

        let motifs = generate_motifs(3);
        assert_eq!(
            motifs,
            vec![
                "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "AGT", "ATA",
                "ATC", "ATG", "ATT", "CAA", "CAC", "CAG", "CAT", "CCA", "CCG", "CCT", "CGA", "CGC",
                "CGG", "CGT", "CTA", "CTC", "CTG", "CTT", "GAA", "GAC", "GAG", "GAT", "GCA", "GCC",
                "GCG", "GCT", "GGA", "GGC", "GGT", "GTA", "GTC", "GTG", "GTT", "TAA", "TAC", "TAG",
                "TAT", "TCA", "TCC", "TCG", "TCT", "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG"
            ]
        );
    }

    #[test]
    fn test_generate_motifs_filters_non_primitive() {
        // unit 4：非最简 motif（含同聚物）不应出现
        let motifs = generate_motifs(4);
        for m in ["AAAA", "CCCC", "GTGT", "ACAC", "ATAT"] {
            assert!(!motifs.contains(&m.to_string()), "{m} should be filtered");
        }
        // 最简 motif 应保留（ACGTAC 是最简 6-mer，只应在 unit 6 中出现）
        for m in ["GTAT", "ACGT", "AAGT"] {
            assert!(motifs.contains(&m.to_string()), "{m} should be kept");
        }
        assert!(!motifs.contains(&"ACGTAC".to_string()));
        assert!(generate_motifs(6).contains(&"ACGTAC".to_string()));

        // 周期不整除长度的 motif 不应被误过滤（ACGAC 周期 3，n=5）
        let motifs = generate_motifs(5);
        assert!(motifs.contains(&"ACGAC".to_string()));
        assert!(motifs.contains(&"AAAAT".to_string())); // 周期 3 不整除 5，仍是最简
        assert!(!motifs.contains(&"AAAAA".to_string())); // 同聚物被过滤

        // 过滤后 unit 模式不再生成重复正则：GTGTGTGTGTGT 只被 (GT) 命中一次
        let regs = UnitAndRepeats::new(2, 2).build_finder_regrex();
        assert!(regs.contains_key("GT") && !regs.contains_key("GTGT"));
        let hits: Vec<_> = regs["GT"].find_iter("GTGTGTGTGTGT").collect();
        assert_eq!(hits.len(), 1);
        assert_eq!((hits[0].start(), hits[0].end()), (0, 12));
    }

    #[test]
    fn test_is_primitive_motif() {
        assert!(!is_primitive_motif("AAAA"));
        assert!(!is_primitive_motif("GTGT"));
        assert!(!is_primitive_motif("ACAC"));
        assert!(is_primitive_motif("ACGT"));
        assert!(is_primitive_motif("ACGAC")); // 周期 3 不整除 5
        assert!(is_primitive_motif("A"));
    }

    #[test]
    fn test_simplify_motif() {
        assert_eq!(simplify_motif("GTGT"), ("GT".to_string(), 2));
        assert_eq!(simplify_motif("A"), ("A".to_string(), 1));
        assert_eq!(simplify_motif("AAAA"), ("A".to_string(), 4));
        assert_eq!(simplify_motif("ACGT"), ("ACGT".to_string(), 1));
        assert_eq!(simplify_motif("ACGAC"), ("ACGAC".to_string(), 1)); // 周期不整除，保持原样
        // 空 motif 不得除零 panic（CLI 层会先拒绝）
        assert_eq!(simplify_motif(""), (String::new(), 1));
    }

    #[test]
    fn test_unit_and_repeats() {
        let unit_and_repeats = UnitAndRepeats::new(2, 2);
        println!("{:?}", unit_and_repeats.build_finder_regrex());
    }
}
