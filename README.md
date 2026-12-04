# hp_tr_finder

[![CI](https://github.com/keithyin/hp_tr_finder/actions/workflows/ci.yml/badge.svg)](https://github.com/keithyin/hp_tr_finder/actions/workflows/ci.yml)
[![Release](https://github.com/keithyin/hp_tr_finder/actions/workflows/release.yml/badge.svg)](https://github.com/keithyin/hp_tr_finder/actions/workflows/release.yml)
[![Crates.io](https://img.shields.io/crates/v/hp_tr_finder.svg)](https://crates.io/crates/hp_tr_finder)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://opensource.org/licenses/MIT)

homopolymer and tandem-repeats finder: 在 FASTA 中查找同聚物与串联重复（pure SSR）并输出 GFF。

## Install

```sh
cargo install hp_tr_finder --features cli
```

## Library

CLI dependencies (`clap`, `noodles-fasta`) are optional, behind the `cli` feature.
Depending on this crate as a library pulls in only `regex` and `intervaltree`:

```toml
[dependencies]
hp_tr_finder = "0.7.0"   # default features contain no CLI deps
```

## Build from source

```sh
cargo build --release --features cli
```

## 用法

```bash
hp_tr_finder <ref|called> <input.fa> --unitAndRepeats 1-3,2-3,3-3,4-3 [--algorithm kmer|regex] [其他选项]
```

- `ref`：输出每条 TR 注释（motif、拷贝数与序列片段）。
- `called`：输出扩区合并后的 TR 区域（`--extLeft` / `--extRight` / `--extRatio` / `--extMax`）。

### 算法选择 `--algorithm`（默认 `kmer`）

- `kmer`（默认）：对每个 unit 大小 k（1-6）将序列一次线性扫描，按 k-mer 分桶收集
  结束位置；同一 k-mer 的升序结束位置列表中相邻差 `== k` 即重复单元连续，
  链长 ≥ min_repeats 产出命中。复杂度约 O(6n)，仅支持 unit 1-6；
  motif 模式按指定 motif 直接扫描位置，motif 长度不限。
- `regex`：逐 motif 构建正则扫描（如 `1-2,2-2` 生成 `(A){2,}`、`(AC){2,}`、…），
  支持任意 unit 大小，可用于与 kmer 结果对比验证。

两种算法在 unit 1-6 范围内输出完全一致（等价性由单元测试与真实数据集校验覆盖）。

### 示例

```bash
# ref 场景，kmer 算法（默认）
hp_tr_finder ref genome.fa --unitAndRepeats 1-3,2-3,3-3,4-3

# 同上，回退 regex 算法对比
hp_tr_finder ref genome.fa --unitAndRepeats 1-3,2-3,3-3,4-3 --algorithm regex

# motif 模式
hp_tr_finder ref genome.fa --motifAndRepeats A-3,AT-2

# called 场景扩区合并
hp_tr_finder called calls.fa --unitAndRepeats 2-2 --extRatio 0.5 --extMax 20
```

输出为 GFF3（默认写到 `${inp}.gff`，可用 `-o` 指定）。

## 文档

- `docs/CHANGELOG.md`：变更记录。
- `docs/known-issues.md`：已知注释冗余问题与修复状态。
