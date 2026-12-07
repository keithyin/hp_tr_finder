# Changelog

本项目从 `0.5.0` 起记录变更。格式参考 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，
版本号遵循 [语义化版本](https://semver.org/lang/zh-CN/)。

## [0.12.0] - 2026-12-06

### Removed（破坏性）

- 彻底移除 regex 算法实现与 `regex` crate 依赖（0.7.0 引入 kmer 后 regex
  已降级为结果对比用的回退路径）：
  - 库 API：删除 `Algorithm` 枚举、`create_finder` 工厂与 `RegexFinder`；
    构建入口统一为 `KmerFinder::new(spec)`（迁移：`create_finder(Algorithm::Kmer, spec)`
    → `KmerFinder::new(spec)`）。
  - CLI：删除 `--algorithm` 参数（kmer 为唯一算法）。
  - `FinderBuildError` 删除 `InvalidRegex` 变体；`UnitAboveMax` 错误信息
    改为提示改用 motif 模式（`--motifAndRepeats`）。
  - `motif::generate_motifs`（仅服务于 regex 路径的 motif 枚举）随之删除；
    kmer 路径的 primitive 过滤使用 `is_primitive_motif`，不受影响。

### Changed

- kmer unit 模式上限由 6 提高到 8（`kmer::MAX_UNIT`），弥补 regex 移除后
  unit 7/8 的能力缺口；更长的重复单位请使用 motif 模式（`--motifAndRepeats`，
  长度不限）。
- 同一 motif 链互相重叠的位点语义以 kmer 为准（0.11.0 已定基准），
  regex 的非重叠 `find_iter` 语义随实现移除而消失。

## [0.11.0] - 2026-12-06

### Changed

- kmer 算法撤销 0.7.0 对正则非重叠语义的对齐（`chain_hits`，src/kmer.rs）：
  同一 motif 的重叠链不再丢弃，全部产出，交由既有旋转/嵌套去重管线裁决
  （链间 shift ≥ 周期视为不同 TR 双保留，见 docs/known-issues.md 问题二）。
  已知算法差异：同 motif 链互相重叠的位点（最小复现 `TTCTTTCTTCTTTCT`，
  unit `4-2`）kmer 报 `[0,8)` 与 `[7,15)` 两条 `(TTCT)2`，regex 的
  `find_iter` 非重叠扫描只报最左的 `[0,8)`；不重叠位点两算法输出仍一致
  （0.7.0 的 70 条真实数据校验结论在不重叠位点继续成立）。

## [0.10.0] - 2026-12-06

### Added

- 返回坐标支持 0-based 与 1-based 两种约定：新增
  `region::CoordinateSystem`（`ZeroBased`：0-based 半开 `[start, end)`
  默认值；`OneBased`：1-based 闭区间 `[start, end]`，TRF 风格），
  `Region2Motif` 携带坐标约定并提供 `coordinate_system()` 查询与
  `into_coordinate_system` 转换（并补充 `Clone`）；`flatten` /
  `to_interval_search_tree` 按约定解释键，两种约定覆盖相同的位置集合。
  `FinderSpec` 新增构建时属性 `coordinate_system`（默认
  `ZeroBased`，行为不变），`find_seq` / `find_seqs` 在去重管线末端
  统一转换，kmer 与 regex 两种算法一致。

## [0.9.0] - 2026-12-04

### Added

- 新增统一查找接口层 `src/api.rs`（唯一推荐入口）：
  - `FinderSpec`：统一规格，`from_unit_spec`（如 `1-3,2-3`）/
    `from_motif_spec`（如 `A-3,AT-2`，含 motif 化简 `GTGT-3 == GT-6`）从
    字符串解析并校验，解析逻辑由 CLI 层移入库中，库外用户可直接使用；
    `dedup_nested`（嵌套去重开关）为构建时属性，经 `.dedup_nested(true)` 设置。
  - `TrFinder` trait（`find_seq(&self, seq)` 单序列）与 `TrFinderSeqs` 扩展
    trait（`find_seqs` 多序列），输出统一为 `Region2Motif<Arc<String>>`；
    `(motif)N` 内联缓存为 finder 内部状态（`RefCell`），不再出现在签名中。
  - `KmerFinder` / `RegexFinder` 两个实现与 `create_finder(algorithm, spec)`
    工厂：按 `Algorithm::{Kmer, Regex}` 构建对应 finder，kmer 的 unit 1-6
    上限与 regex 的正则合法性在该处按算法校验。
  - 专用错误类型（thiserror）：`SpecParseError`（规格解析）与
    `FinderBuildError`（算法构建），错误文案与旧版逐字一致。
- `api.rs` 单元测试：规格解析/化简/校验、算法构建校验，及统一接口下
  kmer 与 regex 的等价性与去重行为测试。
- `region.rs` 新增公共工具：`pattern_motif`（`(motif)N` 标注解析）与
  `expand_one`（单区间扩区）。

### Changed（破坏性）

- 删除旧独立入口 `all_seq_hp_tr_finder` / `single_seq_hp_tr_finder` /
  `hp_tr_finder` / `all_seq_kmer_finder` / `single_seq_kmer_finder` 与类型
  `KmerSpec` / `UnitAndRepeats`（含拼写修正 `build_finder_regrex`）；
  kmer 路径直接消费 `FinderSpec`，多序列循环仅保留 `TrFinderSeqs::find_seqs`。
- `finalize_hits` / `dedup_rotation_hits` / `dedup_nested_hits` 的 `Pat` 泛型
  收敛为具体类型 `Arc<String>`；正则扫描收敛为 `regex_scan(&[HashMap<String,
  Regex>], seq)`（`pub(crate)`）。
- `merge_region` 更名 `merge_regions` 并改为消耗 `Vec<(usize, usize)>` 的
  纯函数（in-out 签名移除）。
- CLI（`main.rs`）迁移到统一接口与上述新签名：删除 `parse_unit_spec` /
  `parse_simplified_motif_spec` / `build_finder_regs` / `build_kmer_spec`，
  改为 `build_spec` + `create_finder` 面向 trait 调用；CLI 命令行行为、
  错误信息与 GFF 输出保持不变，算法等价性端到端测试全部保留。

## [0.7.0] - 2026-12-04

### Added

- 新增基于 k-mer 位置列表的查找算法，CLI 增加 `--algorithm kmer|regex`，
  默认 `kmer`，可选 `regex` 回退到原正则实现对比结果。
  - unit 模式：对每个 unit 大小 k（1-6）一次线性扫描 base-4 编码分桶收集
    各 k-mer 的结束位置（升序）；同一 k-mer 列表中相邻结束位置差 `== k` 即
    重复单元连续，链长 ≥ min_repeats 产出命中 `(first_end - k, last_end)`。
    复杂度约 O(6n)，仅支持 unit 1-6（超出时报错提示用 `--algorithm regex`）。
  - motif 模式：按化简后的指定 motif 直接扫描收集结束位置（不做全编码），
    与 unit 模式共用链式判定，motif 长度不限。
  - 仅处理 primitive k-mer（镜像正则路径的 motif 过滤）；仅匹配大写 ACGT，
    N/小写天然断链，与正则字符级匹配语义一致。
  - 命中写入 `(motif)N` 标注后复用既有旋转/嵌套去重管线，GFF 输出零改动。
- 等价性保证：kmer 与 regex 在 unit 1-6 输出完全一致。为此 kmer 链式判定
  实现了与正则 `find_iter` 一致的同 motif 非重叠语义（保留最左链，丢弃与其
  重叠的后续链）。经 70 条真实 STR 序列（unit `1-2,2-2,3-2,4-2`，开/关
  `--dedupNested`）逐条比对，两算法输出及与旧版 tr-finder 参考注释完全一致。
- 新增 `src/kmer.rs` 模块（`KmerSpec` / `single_seq_kmer_finder` /
  `all_seq_kmer_finder`）及链式判定、编码、等价性等单元与端到端测试。

### Changed

- `lib.rs` 命中写入逻辑抽取为共用 `record_hit`，正则与 kmer 两条路径复用；
  `dedup_rotation_hits` / `dedup_nested_hits` 改为 `pub(crate)`。
- `main.rs` 的 unit/motif spec 解析抽取为 `parse_unit_spec` /
  `parse_simplified_motif_spec`，两种算法共用。

## [0.6.2] - 2026-11-22

### Changed

- `clap`、`noodles-fasta` 改为可选依赖，收进新增的 `cli` feature（不进 default）：
  以 lib 方式依赖 `hp_tr_finder` 时默认只拉 `regex` 和 `intervaltree`，不再编译 CLI 依赖。
- bin 目标加 `required-features = ["cli"]`：未启用 feature 时构建/测试只覆盖 lib，二进制名保持不变。
- 安装二进制命令变为 `cargo install hp_tr_finder --features cli`；
  CI（clippy/test 加 `--all-features`）、release 构建与 Makefile 已同步更新。

## [0.6.0] - 2026-11-21

### Added

- 新增嵌套注释去重，默认关闭，由 flag 启用：CLI 增加 `--dedupNested`，
  lib 侧 `all_seq_hp_tr_finder` / `single_seq_hp_tr_finder` 增加尾参 `dedup_nested: bool`。
- 嵌套去重规则（`dedup_nested_hits`，在旋转去重之后运行）：外层命中完全包含内层命中时
  按拷贝数 `copies = (end - start) / motif 长度` 裁决——内层 copies > 外层 → 仅保留内层；
  内层 copies ≤ 外层 → 保留外层。详见 `docs/known-issues.md` 修复说明。
- 嵌套去重的单元测试与 CLI flag 端到端测试。

### Changed

- `all_seq_hp_tr_finder` / `single_seq_hp_tr_finder` 签名增加 `dedup_nested: bool` 参数
  （破坏性变更）。

## [0.5.0] - 2026-11-20

### Added

- `called` 场景新增区域扩展参数：`--extLeft` / `--extRight` 按固定长度扩展命中区间，
  `--extRatio` 按区间长度比例扩展（并提供 `--extMax` 上限），扩展后重叠或相邻的区间会合并输出。
- 公开 `expand_regions` 与 `merge_region` 工具函数，用于区间扩展与重叠合并。
- 公开 `simplify_motif` 与 `is_primitive_motif`：`motif` 模式会把非最简 motif 化简为最简形式并按拷贝数
  等比放大最小重复数（如 `GTGT-3` 等价于 `GT-6`）。
- `motif` / `unit` 参数校验：空 motif、`min repeats == 0` 等非法输入会给出明确错误信息。
- 补充 `build_finder_regs`、motif 化简、`called` 场景扩区合并等单元测试。

### Changed

- FASTA 解析改用 `noodles-fasta`；重复的序列 ID 按拼接方式合并，并保持首次出现顺序。
- 生成 motif 时过滤非最简 motif（含同聚物，如 `AAAA`、`GTGT`），避免同一串联重复被长短 unit 重复报告，
  同时消除重复正则导致的重复命中。
- 旋转等价命中去重（原 `dedup_overlaps` 内部实现改为 `dedup_rotation_hits`），相邻区间不再视为重叠。
- GFF3 输出的起始坐标改为 1-based（结束坐标保持与 tr-finder 一致的 0-based 风格）。
- `Cargo.toml` 中的项目描述更新为 “Find homopolymers and tandem repeats in a FASTA file.”。
