pub use intervaltree;

pub mod api;
pub mod dedup;
pub mod finder;
pub mod kmer;
pub mod motif;
pub mod region;

// 统一查找接口（推荐入口）：FinderSpec 规格解析 + TrFinder trait + 工厂
pub use api::{
    TrFinder, TrFinderSeqs, create_finder, Algorithm, FinderSpec, KmerFinder, RegexFinder,
};

// 对外公共 API（re-export，调用方无需关心具体模块划分）
pub use finder::{all_seq_hp_tr_finder, hp_tr_finder, single_seq_hp_tr_finder};
pub use kmer::{all_seq_kmer_finder, single_seq_kmer_finder, KmerSpec};
pub use motif::{is_primitive_motif, simplify_motif, UnitAndRepeats};
pub use region::{expand_regions, merge_region, Pos2Regions, Region2Motif};

// crate 内共享（正则与 kmer 两条查找路径共用的收尾管线：物化 + 去重）
pub(crate) use dedup::{dedup_nested_hits, dedup_rotation_hits};
pub(crate) use finder::finalize_hits;
