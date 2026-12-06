pub use intervaltree;

pub mod api;
mod dedup;
mod finder;
pub mod kmer;
pub mod motif;
pub mod region;

// 统一查找接口（推荐入口）：FinderSpec 规格解析 + TrFinder trait + 工厂
pub use api::{
    Algorithm, FinderBuildError, FinderSpec, KmerFinder, RegexFinder, SpecMode, SpecParseError,
    TrFinder, TrFinderSeqs, create_finder,
};

// 对外公共 API（re-export，调用方无需关心具体模块划分）
pub use motif::{is_primitive_motif, simplify_motif};
pub use region::{
    CoordinateSystem, Pos2Regions, Region2Motif, expand_one, expand_regions, merge_regions,
    pattern_motif,
};

// crate 内共享（正则与 kmer 两条查找路径共用的去重管线）
use dedup::{dedup_nested_hits, dedup_rotation_hits};
