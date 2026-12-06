//! 统一查找接口层：`FinderSpec` 规格解析 + `TrFinder` trait + 各算法实现。
//!
//! 调用方通过 `create_finder` 按算法构建 finder，面向 `TrFinder` trait 使用，
//! 无需感知 kmer / regex 两条路径的模块差异；`(motif)N` 内联缓存为 finder
//! 内部状态（`RefCell`，跨调用复用），`dedup_nested` 为 `FinderSpec` 的构建时
//! 属性，输出统一为 `Region2Motif<Arc<String>>`。

use std::{borrow::Borrow, cell::RefCell, collections::HashMap, hash::Hash, sync::Arc};

use regex::Regex;
use thiserror::Error;

use crate::{
    finder, kmer,
    motif::{generate_motifs, simplify_motif},
    region::{CoordinateSystem, Region2Motif},
};

/// TR 查找算法。
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Algorithm {
    /// k-mer 位置列表 + 链式判定（默认算法；unit 模式仅支持 1-6，motif
    /// 模式按指定 motif 直接扫描位置）
    Kmer,
    /// 逐 motif 正则扫描，支持任意 unit 大小，可用于与 kmer 结果对比验证
    Regex,
}

/// 规格模式：unit 模式为 (unit, min_repeats) 列表；motif 模式为化简后的
/// (motif, min_repeats) 列表。
#[derive(Clone, Debug)]
pub enum SpecMode {
    Units(Vec<(u8, u8)>),
    Motifs(Vec<(String, usize)>),
}

/// 规格字符串解析错误（`FinderSpec::from_*` 返回）。
#[derive(Debug, Error)]
pub enum SpecParseError {
    #[error("invalid unit-repeats spec: '{item}', expected N-N")]
    InvalidUnitItem { item: String },
    #[error("invalid motif-repeats spec: '{item}', expected N-N")]
    InvalidMotifItem { item: String },
    #[error("invalid unit size: '{value}'")]
    InvalidUnitSize { value: String },
    #[error("invalid min repeats: '{value}'")]
    InvalidMinRepeats { value: String },
    #[error("unit size must be >= 1, got '{value}'")]
    ZeroUnitSize { value: String },
    #[error("min repeats must be >= 1, got '{value}'")]
    ZeroMinRepeats { value: String },
    #[error("motif must not be empty, got spec '{item}'")]
    EmptyMotif { item: String },
}

/// finder 构建错误（`create_finder` / `KmerFinder::new` / `RegexFinder::new`
/// 返回）：按算法校验规格（kmer 的 unit 1-6 上限、regex 的正则合法性）。
#[derive(Debug, Error)]
pub enum FinderBuildError {
    #[error(
        "kmer algorithm supports unit 1-{max} only, got '{unit}'; use --algorithm regex for larger units"
    )]
    UnitAboveMax { max: u8, unit: u8 },
    #[error("invalid regex from motif '{motif}': {source}")]
    InvalidRegex {
        motif: String,
        #[source]
        source: regex::Error,
    },
}

/// 统一查找规格：unit 或 motif 模式 + 构建时 dedup_nested 开关与
/// 返回坐标约定。
#[derive(Clone, Debug)]
pub struct FinderSpec {
    mode: SpecMode,
    dedup_nested: bool,
    coordinate_system: CoordinateSystem,
}

impl FinderSpec {
    /// 解析 unit 规格字符串（如 `1-3,2-3`）。校验格式与取值范围，
    /// unit 上限由各算法构建时自行限定。
    pub fn from_unit_spec(spec: &str) -> Result<Self, SpecParseError> {
        let mut units = Vec::new();
        for item in spec.trim().split(',') {
            let (unit, min_repeats) =
                item.split_once('-')
                    .ok_or(SpecParseError::InvalidUnitItem {
                        item: item.to_string(),
                    })?;
            let unit: u8 = unit.parse().map_err(|_| SpecParseError::InvalidUnitSize {
                value: unit.to_string(),
            })?;
            let min_repeats: u8 =
                min_repeats
                    .parse()
                    .map_err(|_| SpecParseError::InvalidMinRepeats {
                        value: min_repeats.to_string(),
                    })?;
            if unit == 0 {
                return Err(SpecParseError::ZeroUnitSize {
                    value: unit.to_string(),
                });
            }
            if min_repeats == 0 {
                // `(motif){0,}` 会匹配空串，产出无意义的零长度注释
                return Err(SpecParseError::ZeroMinRepeats {
                    value: min_repeats.to_string(),
                });
            }
            units.push((unit, min_repeats));
        }
        Ok(FinderSpec {
            mode: SpecMode::Units(units),
            dedup_nested: false,
            coordinate_system: CoordinateSystem::default(),
        })
    }

    /// 解析 motif 规格字符串（如 `A-3,AT-2`）：每个 motif 化简为最简
    /// （primitive）形式，min_repeats 按拷贝数等比放大（GTGT-3 == GT-6）；
    /// 化简后重复的 motif 保留更严格的 min_repeats。
    pub fn from_motif_spec(spec: &str) -> Result<Self, SpecParseError> {
        let mut simplified: HashMap<String, usize> = HashMap::new();
        for item in spec.trim().split(',') {
            let item = item.trim();
            let (motif, min_repeats) =
                item.split_once('-')
                    .ok_or(SpecParseError::InvalidMotifItem {
                        item: item.to_string(),
                    })?;
            let min_repeats: usize =
                min_repeats
                    .parse()
                    .map_err(|_| SpecParseError::InvalidMinRepeats {
                        value: min_repeats.to_string(),
                    })?;
            if motif.is_empty() {
                // 例如 `--motifAndRepeats=-2`：split_once 把 '-' 当分隔符，motif 为空
                return Err(SpecParseError::EmptyMotif {
                    item: item.to_string(),
                });
            }
            if min_repeats == 0 {
                // `(motif){0,}` 会匹配空串，产出无意义的零长度注释
                return Err(SpecParseError::ZeroMinRepeats {
                    value: min_repeats.to_string(),
                });
            }
            let (root, copy_num) = simplify_motif(motif);
            let entry = simplified.entry(root).or_insert(0);
            *entry = (*entry).max(min_repeats * copy_num);
        }
        Ok(FinderSpec {
            mode: SpecMode::Motifs(simplified.into_iter().collect()),
            dedup_nested: false,
            coordinate_system: CoordinateSystem::default(),
        })
    }

    /// 设置嵌套去重开关（构建时属性，默认 false）：开启后，
    /// 完全嵌套于外层命中的内层注释按拷贝数裁决去重。
    pub fn dedup_nested(mut self, dedup_nested: bool) -> Self {
        self.dedup_nested = dedup_nested;
        self
    }

    /// 设置返回坐标约定（构建时属性，默认 `CoordinateSystem::ZeroBased`
    /// 即 0-based 半开 `[start, end)`）：`CoordinateSystem::OneBased` 使
    /// `find_seq` / `find_seqs` 返回的 `(start, end)` 为 1-based 闭区间
    /// `[start, end]`（`(motif)N` 拷贝数不受影响）。
    pub fn coordinate_system(mut self, coordinate_system: CoordinateSystem) -> Self {
        self.coordinate_system = coordinate_system;
        self
    }

    /// 规格模式（unit / motif）。
    pub fn mode(&self) -> &SpecMode {
        &self.mode
    }

    /// 返回坐标约定（与 builder `coordinate_system` 同名的 getter 以
    /// `get_` 前缀区分）。
    pub fn get_coordinate_system(&self) -> CoordinateSystem {
        self.coordinate_system
    }

    pub(crate) fn is_dedup_nested(&self) -> bool {
        self.dedup_nested
    }
}

/// 统一查找接口：单条序列的 TR 查找，输出统一为 `Region2Motif<Arc<String>>`。
/// `(motif)N` 内联缓存由实现内部持有（构建时创建，跨调用复用）；
/// 返回坐标约定由 `FinderSpec::coordinate_system` 决定（默认 0-based
/// 半开 `[start, end)`，可选 1-based 闭区间 `[start, end]`）。
/// 由 `KmerFinder` / `RegexFinder` 实现；多条序列查找见 `TrFinderSeqs`
/// 扩展 trait（独立定义以保持本 trait 的 dyn 兼容）。
pub trait TrFinder: std::fmt::Debug {
    /// 单条序列查找：扫描产出裸 candidate 后，由共享管线 `finalize_hits`
    /// 统一物化（`(motif)N` 标注 + 内联缓存）并去重。
    fn find_seq(&self, seq: &str) -> Region2Motif<Arc<String>>;
}

/// 多条序列查找扩展：逐序列调用 `find_seq`，共享 finder 内部的内联缓存。
/// 为所有 `TrFinder`（含 `Box<dyn TrFinder>`）自动实现。
pub trait TrFinderSeqs: TrFinder {
    fn find_seqs<SeqK, SeqV>(
        &self,
        seqs: &HashMap<SeqK, SeqV>,
    ) -> HashMap<SeqK, Region2Motif<Arc<String>>>
    where
        SeqK: Clone + Eq + Hash,
        SeqV: Borrow<String>,
    {
        seqs.iter()
            .map(|(seq_name, seq)| {
                let region2motif = self.find_seq(seq.borrow());
                (seq_name.clone(), region2motif)
            })
            .collect()
    }
}

impl<T: TrFinder + ?Sized> TrFinderSeqs for T {}

/// kmer 算法实现（`crate::kmer` 路径的统一接口封装）。
pub struct KmerFinder {
    spec: FinderSpec,
    match_patterns: RefCell<HashMap<String, Arc<String>>>,
}

impl std::fmt::Debug for KmerFinder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // 缓存随查找累积，不进 Debug 输出
        f.debug_struct("KmerFinder")
            .field("spec", &self.spec)
            .field("cached_patterns", &self.match_patterns.borrow().len())
            .finish()
    }
}

impl KmerFinder {
    /// 由 `FinderSpec` 构建。unit 模式校验 k 上限 1-6（超出时提示改用
    /// regex 算法）；motif 模式长度不限。
    pub fn new(spec: FinderSpec) -> Result<Self, FinderBuildError> {
        if let SpecMode::Units(units) = spec.mode() {
            for &(unit, _) in units {
                if unit > kmer::MAX_UNIT {
                    return Err(FinderBuildError::UnitAboveMax {
                        max: kmer::MAX_UNIT,
                        unit,
                    });
                }
            }
        }
        Ok(Self {
            spec,
            match_patterns: RefCell::new(HashMap::new()),
        })
    }
}

impl TrFinder for KmerFinder {
    fn find_seq(&self, seq: &str) -> Region2Motif<Arc<String>> {
        let hits = match self.spec.mode() {
            SpecMode::Units(units) => kmer::unit_hits(seq, units),
            SpecMode::Motifs(motifs) => kmer::motif_hits(seq, motifs),
        };
        let mut match_patterns = self.match_patterns.borrow_mut();
        let region2motif =
            finder::finalize_hits(hits, &mut match_patterns, self.spec.is_dedup_nested());
        // 坐标转换在去重后进行：管线内部始终基于 0-based 半开区间
        region2motif.into_coordinate_system(self.spec.get_coordinate_system())
    }
}

/// regex 算法实现（`crate::finder` 路径的统一接口封装）。
pub struct RegexFinder {
    regs: Vec<HashMap<String, Regex>>,
    dedup_nested: bool,
    coordinate_system: CoordinateSystem,
    match_patterns: RefCell<HashMap<String, Arc<String>>>,
}

impl std::fmt::Debug for RegexFinder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // 正则映射与缓存体量大，Debug 只输出规模
        f.debug_struct("RegexFinder")
            .field("regex_maps", &self.regs.len())
            .field(
                "total_regexes",
                &self.regs.iter().map(HashMap::len).sum::<usize>(),
            )
            .field("dedup_nested", &self.dedup_nested)
            .field("cached_patterns", &self.match_patterns.borrow().len())
            .finish()
    }
}

/// unit 模式的正则映射：枚举 primitive motif 构建 `(motif){min_repeats,}`。
/// primitive motif 由合法碱基组成，正则必合法。
fn build_unit_regex_map(unit: u8, min_repeats: u8) -> HashMap<String, Regex> {
    generate_motifs(unit)
        .into_iter()
        .map(|motif| {
            let regex_str = format!("({motif}){{{min_repeats},}}");
            let reg = Regex::new(&regex_str).expect("primitive motif yields a valid regex");
            (motif, reg)
        })
        .collect()
}

impl RegexFinder {
    /// 由 `FinderSpec` 构建正则映射。unit 模式：每个 unit 大小一张
    /// `HashMap<motif, Regex>`（枚举 primitive motif）；motif 模式：单张
    /// 映射，非法 motif（如 `[`）在构建正则时报错。支持任意 unit 大小。
    pub fn new(spec: FinderSpec) -> Result<Self, FinderBuildError> {
        let regs = match spec.mode() {
            SpecMode::Units(units) => units
                .iter()
                .map(|&(unit, min_repeats)| build_unit_regex_map(unit, min_repeats))
                .collect(),
            SpecMode::Motifs(motifs) => {
                let mut regs = HashMap::new();
                for (motif, min_repeats) in motifs {
                    let regex_str = format!("({motif}){{{min_repeats},}}");
                    let reg = Regex::new(&regex_str).map_err(|source| {
                        FinderBuildError::InvalidRegex {
                            motif: motif.clone(),
                            source,
                        }
                    })?;
                    regs.insert(motif.clone(), reg);
                }
                vec![regs]
            }
        };
        Ok(Self {
            regs,
            dedup_nested: spec.is_dedup_nested(),
            coordinate_system: spec.get_coordinate_system(),
            match_patterns: RefCell::new(HashMap::new()),
        })
    }
}

impl TrFinder for RegexFinder {
    fn find_seq(&self, seq: &str) -> Region2Motif<Arc<String>> {
        let hits = finder::regex_scan(&self.regs, seq);
        let mut match_patterns = self.match_patterns.borrow_mut();
        let region2motif =
            finder::finalize_hits(hits, &mut match_patterns, self.dedup_nested);
        // 坐标转换在去重后进行：管线内部始终基于 0-based 半开区间
        region2motif.into_coordinate_system(self.coordinate_system)
    }
}

/// 统一工厂：按算法与规格构建 finder。规格校验在此处按算法执行
/// （kmer 的 unit 1-6 上限、regex 的正则合法性）。
pub fn create_finder(
    algorithm: Algorithm,
    spec: FinderSpec,
) -> Result<Box<dyn TrFinder>, FinderBuildError> {
    match algorithm {
        Algorithm::Kmer => Ok(Box::new(KmerFinder::new(spec)?)),
        Algorithm::Regex => Ok(Box::new(RegexFinder::new(spec)?)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 展开一条序列的命中为升序 (start, end, pattern) 列表，便于比较。
    fn sorted_hits(res: &Region2Motif<Arc<String>>) -> Vec<(usize, usize, String)> {
        let mut hits: Vec<_> = res
            .iter()
            .map(|(&(s, e), pat)| (s, e, pat.to_string()))
            .collect();
        hits.sort();
        hits
    }

    #[test]
    fn unit_spec_parses() {
        match FinderSpec::from_unit_spec("1-3,2-2,6-4")
            .unwrap()
            .mode()
            .clone()
        {
            SpecMode::Units(units) => assert_eq!(units, vec![(1, 3), (2, 2), (6, 4)]),
            other => panic!("expected Units, got {other:?}"),
        }
    }

    #[test]
    fn unit_spec_rejects_invalid_items() {
        // malformed item: no '-'
        let err = FinderSpec::from_unit_spec("1-2,zz").unwrap_err();
        assert!(
            err.to_string().contains("expected N-N"),
            "unexpected error: {err}"
        );

        // non-numeric min repeats
        let err = FinderSpec::from_unit_spec("1-x").unwrap_err();
        assert!(
            err.to_string().contains("invalid min repeats"),
            "unexpected error: {err}"
        );

        // zero unit size
        let err = FinderSpec::from_unit_spec("0-2").unwrap_err();
        assert!(
            err.to_string().contains("unit size must be >= 1"),
            "unexpected error: {err}"
        );

        // zero min repeats 会产生 {0,} 的零长度注释
        let err = FinderSpec::from_unit_spec("1-0").unwrap_err();
        assert!(
            err.to_string().contains("min repeats must be >= 1"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn motif_spec_simplifies_and_merges() {
        // GTGT-3 化简为 GT-6；AT 保持 AT-2
        match FinderSpec::from_motif_spec("GTGT-3,AT-2")
            .unwrap()
            .mode()
            .clone()
        {
            SpecMode::Motifs(mut motifs) => {
                motifs.sort();
                assert_eq!(motifs, vec![("AT".to_string(), 2), ("GT".to_string(), 6)]);
            }
            other => panic!("expected Motifs, got {other:?}"),
        }

        // 重复化简到同一 motif 时保留更严格的 min_repeats：GT-2 + GTGT-3 -> GT-6
        match FinderSpec::from_motif_spec("GT-2,GTGT-3")
            .unwrap()
            .mode()
            .clone()
        {
            SpecMode::Motifs(motifs) => {
                assert_eq!(motifs, vec![("GT".to_string(), 6)]);
            }
            other => panic!("expected Motifs, got {other:?}"),
        }
    }

    #[test]
    fn motif_spec_rejects_invalid_items() {
        // malformed item: no '-'
        let err = FinderSpec::from_motif_spec("A2").unwrap_err();
        assert!(
            err.to_string().contains("invalid motif-repeats spec"),
            "unexpected error: {err}"
        );

        // `--motifAndRepeats=-2`：motif 为空（'-' 被当作分隔符），不得 panic
        let err = FinderSpec::from_motif_spec("-2").unwrap_err();
        assert!(
            err.to_string().contains("motif must not be empty"),
            "unexpected error: {err}"
        );

        // zero min repeats
        let err = FinderSpec::from_motif_spec("AT-0").unwrap_err();
        assert!(
            err.to_string().contains("min repeats must be >= 1"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn dedup_nested_defaults_false_and_builder_sets_it() {
        assert!(!FinderSpec::from_unit_spec("1-3").unwrap().is_dedup_nested());
        assert!(
            FinderSpec::from_unit_spec("1-3")
                .unwrap()
                .dedup_nested(true)
                .is_dedup_nested()
        );
    }

    #[test]
    fn coordinate_system_defaults_to_zero_based_and_builder_sets_it() {
        let spec = FinderSpec::from_unit_spec("1-3").unwrap();
        assert_eq!(spec.get_coordinate_system(), CoordinateSystem::ZeroBased);
        assert_eq!(
            FinderSpec::from_motif_spec("A-3")
                .unwrap()
                .coordinate_system(CoordinateSystem::OneBased)
                .get_coordinate_system(),
            CoordinateSystem::OneBased
        );
    }

    #[test]
    fn find_seq_supports_zero_and_one_based_coordinates() {
        // "AT".repeat(5)：0-based 半开 [0, 10)，1-based 闭 [1, 10]
        let seqs = HashMap::from([("s".to_string(), "AT".repeat(5))]);
        for algorithm in [Algorithm::Kmer, Algorithm::Regex] {
            let zero = create_finder(
                algorithm,
                FinderSpec::from_unit_spec("2-3").unwrap(),
            )
            .unwrap()
            .find_seqs(&seqs);
            assert_eq!(
                sorted_hits(&zero["s"]),
                vec![(0, 10, "(AT)5".to_string())],
                "{algorithm:?}"
            );

            let one = create_finder(
                algorithm,
                FinderSpec::from_unit_spec("2-3")
                    .unwrap()
                    .coordinate_system(CoordinateSystem::OneBased),
            )
            .unwrap()
            .find_seqs(&seqs);
            let res = &one["s"];
            assert_eq!(res.coordinate_system(), CoordinateSystem::OneBased);
            assert_eq!(
                sorted_hits(res),
                vec![(1, 10, "(AT)5".to_string())],
                "{algorithm:?}"
            );
            // flatten 按约定解释键：两种约定覆盖同一批 0-based 位置
            let positions: std::collections::BTreeSet<_> =
                res.flatten().keys().copied().collect();
            assert_eq!(positions, (0..10).collect::<std::collections::BTreeSet<_>>());
        }
    }

    #[test]
    fn kmer_finder_rejects_unit_above_max() {
        let spec = FinderSpec::from_unit_spec("1-3,7-2").unwrap();
        let err = KmerFinder::new(spec).unwrap_err();
        assert!(
            err.to_string().contains("unit 1-6") && err.to_string().contains("--algorithm regex"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn regex_finder_accepts_unit_above_max() {
        let spec = FinderSpec::from_unit_spec("7-2").unwrap();
        assert!(RegexFinder::new(spec).is_ok());
    }

    #[test]
    fn regex_finder_builds_one_regex_map_per_unit() {
        let finder = RegexFinder::new(FinderSpec::from_unit_spec("1-3,2-2").unwrap()).unwrap();
        assert_eq!(finder.regs.len(), 2);

        // unit 1: homopolymer motifs only, min repeats 3.
        let unit1 = &finder.regs[0];
        assert_eq!(
            unit1
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            ["A", "C", "G", "T"]
                .into_iter()
                .map(str::to_string)
                .collect()
        );
        let a3 = &unit1["A"];
        assert_eq!(a3.as_str(), "(A){3,}");
        assert!(a3.is_match("AAAA"));
        assert!(!a3.is_match("AA"));

        // unit 2: all non-degenerate dinucleotide motifs, min repeats 2.
        let unit2 = &finder.regs[1];
        assert_eq!(unit2.len(), 12);
        let ac2 = &unit2["AC"];
        assert_eq!(ac2.as_str(), "(AC){2,}");
        assert!(ac2.is_match("ACAC"));
        assert!(!ac2.is_match("AC"));
    }

    #[test]
    fn regex_finder_motif_mode_builds_a_single_map() {
        let finder = RegexFinder::new(FinderSpec::from_motif_spec("A-2,AT-2").unwrap()).unwrap();
        assert_eq!(finder.regs.len(), 1);

        let map = &finder.regs[0];
        assert_eq!(map.len(), 2);
        let at2 = &map["AT"];
        assert_eq!(at2.as_str(), "(AT){2,}");
        assert!(at2.is_match("ATATAT"));
        assert!(!at2.is_match("AT"));
    }

    #[test]
    fn regex_finder_rejects_invalid_regex_motif() {
        // motif that yields an invalid regex: '[' alone is an unclosed class.
        let spec = FinderSpec::from_motif_spec("[-2").unwrap();
        let err = create_finder(Algorithm::Regex, spec).unwrap_err();
        assert!(
            err.to_string().contains("invalid regex"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn empty_unit_spec_is_an_error() {
        // 空字符串切分出空 item，按 N-N 格式错误处理
        // （CLI 层未传任何规格时另有 must specify 的 clap group 校验）
        let err = FinderSpec::from_unit_spec("").unwrap_err();
        assert!(
            err.to_string().contains("expected N-N"),
            "unexpected error: {err}"
        );
    }

    /// 展开全部序列命中为 BTreeMap<seq, 升序 (start, end, pattern)>，便于整体比较。
    fn sorted_all(
        res: &HashMap<String, Region2Motif<Arc<String>>>,
    ) -> std::collections::BTreeMap<String, Vec<(usize, usize, String)>> {
        res.iter()
            .map(|(k, v)| (k.clone(), sorted_hits(v)))
            .collect()
    }

    #[test]
    fn unified_interface_kmer_regex_agree() {
        let mut seqs = HashMap::new();
        seqs.insert("s1".to_string(), "AT".repeat(5));
        seqs.insert("s2".to_string(), "GAAAGAAAGAAAGAAA".to_string());

        let kmer = create_finder(
            Algorithm::Kmer,
            FinderSpec::from_unit_spec("2-3")
                .unwrap()
                .dedup_nested(true),
        )
        .unwrap()
        .find_seqs(&seqs);
        let regex = create_finder(
            Algorithm::Regex,
            FinderSpec::from_unit_spec("2-3")
                .unwrap()
                .dedup_nested(true),
        )
        .unwrap()
        .find_seqs(&seqs);

        assert_eq!(sorted_hits(&kmer["s1"]), vec![(0, 10, "(AT)5".to_string())]);
        assert_eq!(sorted_all(&kmer), sorted_all(&regex));
    }

    #[test]
    fn unified_interface_dedup_nested_flag() {
        // (GAAA)4 内部嵌套 (A)3：flag=false 保留 5 条，flag=true 只留外层
        let mut seqs = HashMap::new();
        seqs.insert("s".to_string(), "GAAAGAAAGAAAGAAA".to_string());
        let spec = FinderSpec::from_unit_spec("1-3,4-3").unwrap();

        let finder = create_finder(Algorithm::Kmer, spec.clone()).unwrap();
        assert_eq!(finder.find_seqs(&seqs)["s"].value.len(), 5);
        let res = create_finder(Algorithm::Kmer, spec.clone().dedup_nested(true))
            .unwrap()
            .find_seqs(&seqs);
        assert_eq!(sorted_hits(&res["s"]), vec![(0, 16, "(GAAA)4".to_string())]);

        let finder = create_finder(Algorithm::Regex, spec.clone()).unwrap();
        assert_eq!(finder.find_seqs(&seqs)["s"].value.len(), 5);
        let res = create_finder(Algorithm::Regex, spec.dedup_nested(true))
            .unwrap()
            .find_seqs(&seqs);
        assert_eq!(sorted_hits(&res["s"]), vec![(0, 16, "(GAAA)4".to_string())]);
    }

    #[test]
    fn unified_interface_motif_mode() {
        // TATATATATATAT：TA 六个拷贝 [0,12)，AT 旋转 [1,13)，去重留最左的 (TA)6
        let mut seqs = HashMap::new();
        seqs.insert("s".to_string(), "TATATATATATAT".to_string());
        let finder = create_finder(
            Algorithm::Kmer,
            FinderSpec::from_motif_spec("AT-3,TA-3").unwrap(),
        )
        .unwrap();
        let res = finder.find_seqs(&seqs);
        assert_eq!(sorted_hits(&res["s"]), vec![(0, 12, "(TA)6".to_string())]);
    }
}
