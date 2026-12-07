//! Motif 工具：primitive 判定与最简形式化简。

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
}
