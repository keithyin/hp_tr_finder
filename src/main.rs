use clap::{Parser, ValueEnum};
use hp_tr_finder::{
    Algorithm as ApiAlgorithm, FinderSpec, Region2Motif, TrFinderSeqs, create_finder, expand_one,
    expand_regions, merge_regions, pattern_motif,
};
use noodles_fasta as fasta;
use std::{
    collections::HashMap,
    error::Error,
    fs::File,
    io::{BufReader, BufWriter, Write},
    sync::Arc,
};

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum)]
enum Scenario {
    Ref,
    Called,
}

/// TR 查找算法：
/// - kmer（默认）：k-mer 位置列表 + 链式判定（gap == k），O(6n) 线性扫描；
///   unit 模式仅支持 1-6，motif 模式按指定 motif 直接扫描位置
/// - regex：逐 motif 构建正则扫描，支持任意 unit 大小，用于结果对比
#[derive(Copy, Clone, PartialEq, Eq, ValueEnum)]
enum Algorithm {
    Kmer,
    Regex,
}

#[derive(Parser)]
#[command(
    name = "hp_tr_finder",
    version,
    about = "Find homopolymers and tandem repeats in a FASTA file.",
    long_about = "\
Given the fasta file and units_and_min_repeats setting, the program will output the tandem-repeats area in the fasta file.

Algorithm overview (kmer, default): for each seq in the fasta file, do the following steps
    1) for each unit size k (1-6), scan the sequence once, bucketing the end position of every k-mer occurrence;
    2) within each k-mer's ascending end-position list, consecutive positions with gap == k form a repeat
       chain; a chain of >= min_repeats units yields a pure-SSR hit (first_end - k, last_end);
    3) dedup rotation-redundant and (optionally) nested hits, then output the result.

Algorithm overview (regex, --algorithm regex): same pipeline, but steps 1-2 are replaced by per-motif
regex scanning, e.g. 1-2,2-2 generates [ACGT]{2,} (AC){2,}, (AG){2,}, (AT){2,}, ... regexes.
"
)]
struct Cli {
    /// which scenario the program runs on
    #[arg(help = "which scenario the program runs on")]
    scenario: Scenario,

    /// TR finding algorithm: kmer (default, position-list based, unit 1-6) or regex
    #[arg(
        long = "algorithm",
        value_enum,
        default_value = "kmer",
        help = "TR finding algorithm: kmer (default, position-list based, unit 1-6) or regex (fallback for comparison)"
    )]
    algorithm: Algorithm,

    /// input fasta file
    #[arg(help = "input fasta file")]
    inp: String,

    /// unit and min repeats. 1-3,2-3,3-3,4-3
    #[arg(
        long = "unitAndRepeats",
        help = "unit and min repeats. 1-3,2-3,3-3,4-3",
        group = "spec"
    )]
    unit_and_min_repeats: Option<String>,

    /// motif and min repeats. A-3,AT-3
    #[arg(
        long = "motifAndRepeats",
        help = "motif and min repeats. A-3,AT-3",
        group = "spec"
    )]
    motif_and_min_repeats: Option<String>,

    /// output filepath; if not given, ${inp}.gff will be generated
    #[arg(
        short = 'o',
        long = "oupPath",
        help = "output filepath; if not given, ${inp}.gff will be generated"
    )]
    oup_filepath: Option<String>,

    /// extending the tr-region. Only effective in 'called' scenario
    #[arg(
        long = "extLeft",
        default_value_t = 0,
        help = "extending the tr-region. Only effective in 'called' scenario"
    )]
    extend_left: usize,

    /// extending the tr-region. Only effective in 'called' scenario
    #[arg(
        long = "extRight",
        default_value_t = 0,
        help = "extending the tr-region. Only effective in 'called' scenario"
    )]
    extend_right: usize,

    /// extend left/right according to origin_tr_region_len * extRatio; if
    /// provided, it will invalidate extLeft/extRight. Only effective in 'called' scenario
    #[arg(
        long = "extRatio",
        help = "extend left right according to origin_tr_region_len * extRatio. if provided, it will invalidate extLeft/extRight. Only effective in 'called' scenario"
    )]
    extend_ratio: Option<f32>,

    /// extMax and extRatio are used together. Only effective in 'called' scenario
    #[arg(
        long = "extMax",
        help = "extMax and extRatio are used together. Only effective in 'called' scenario"
    )]
    extend_max: Option<usize>,

    /// dedup annotations fully nested inside an outer hit by copy number:
    /// keep the outer when inner copies <= outer copies, else keep only the inner
    #[arg(
        long = "dedupNested",
        help = "dedup annotations fully nested inside an outer hit by copy number: keep the outer when inner copies <= outer copies, else keep only the inner"
    )]
    dedup_nested: bool,
}

impl Cli {
    fn get_oup_filepath(&self) -> String {
        match self.oup_filepath.as_ref() {
            Some(path) => path.clone(),
            None => format!(
                "{}.gff",
                self.inp
                    .rsplit_once('.')
                    .map_or(self.inp.as_str(), |(s, _)| s)
            ),
        }
    }
}

/// 解析 CLI 规格参数为统一的 `FinderSpec`：字符串解析、motif 化简
/// （GTGT-3 == GT-6）、基础校验与 dedup_nested 开关均在库层完成；
/// kmer unit 1-6 上限与 regex 正则合法性由 `create_finder` 按算法校验。
fn build_spec(cli: &Cli) -> Result<FinderSpec, String> {
    let spec = if let Some(spec) = &cli.unit_and_min_repeats {
        FinderSpec::from_unit_spec(spec).map_err(|e| e.to_string())?
    } else if let Some(spec) = &cli.motif_and_min_repeats {
        FinderSpec::from_motif_spec(spec).map_err(|e| e.to_string())?
    } else {
        return Err("must specify --unitAndRepeats or --motifAndRepeats".to_string());
    };
    Ok(spec.dedup_nested(cli.dedup_nested))
}

/// Parse a FASTA file into (id, seq) records in file order via noodles-fasta.
/// Duplicate ids are merged by concatenation at parse time (scaffold-style
/// FASTA can repeat a contig name), first-appearance order is preserved; the
/// FASTA header's first whitespace-separated token is the id.
fn parse_fasta(path: &str) -> Result<Vec<(String, String)>, Box<dyn Error>> {
    let file = File::open(path)?;
    let mut reader = fasta::io::Reader::new(BufReader::new(file));

    let mut records: Vec<(String, String)> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();

    for result in reader.records() {
        let record = result?;
        let id = str::from_utf8(record.name())
            .map_err(|e| format!("FASTA record name in {path} is not valid UTF-8: {e}"))?
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_string();
        let seq = str::from_utf8(record.sequence().as_ref())
            .map_err(|e| format!("FASTA sequence for {id} is not valid UTF-8: {e}"))?
            .to_string();

        match index.get(&id) {
            Some(&i) => records[i].1.push_str(&seq),
            None => {
                index.insert(id.clone(), records.len());
                records.push((id, seq));
            }
        }
    }

    Ok(records)
}

/// 计算一个命中区间的左右扩区量：提供 extRatio 时按区域长度比例扩区
/// （左右各 `region_len * ratio`，受 extMax 上限约束），且优先于 extLeft/extRight；
/// 否则使用 extLeft/extRight。
fn extend_amounts(cli: &Cli, region_len: usize) -> (usize, usize) {
    match cli.extend_ratio {
        Some(ratio) => {
            let ext = (region_len as f32 * ratio) as usize;
            let ext = cli.extend_max.map_or(ext, |max| ext.min(max));
            (ext, ext)
        }
        None => (cli.extend_left, cli.extend_right),
    }
}

fn tr_finder(cli: &Cli) -> Result<(), Box<dyn Error>> {
    // 输出按 FASTA 文件顺序（重复 id 已在解析时合并）。
    let records = parse_fasta(&cli.inp)?;
    let seqs: HashMap<String, String> = records.iter().cloned().collect();

    let spec = build_spec(cli).map_err(|e| -> Box<dyn Error> { e.into() })?;
    let finder = create_finder(
        match cli.algorithm {
            Algorithm::Kmer => ApiAlgorithm::Kmer,
            Algorithm::Regex => ApiAlgorithm::Regex,
        },
        spec,
    )
    .map_err(|e| -> Box<dyn Error> { e.into() })?;

    let res: HashMap<String, Region2Motif<Arc<String>>> = finder.find_seqs(&seqs);

    let cmd_line = std::env::args().collect::<Vec<_>>().join(" ");
    let mut writer = BufWriter::new(File::create(cli.get_oup_filepath())?);
    writeln!(&mut writer, "##gff-version 3")?;
    writeln!(&mut writer, "# {cmd_line}")?;

    // Iterate in FASTA order, not HashMap order.
    for (name, seq) in &records {
        match cli.scenario {
            Scenario::Ref => {
                let mut annotations: Vec<_> =
                    res.get(name).into_iter().flat_map(|r| r.iter()).collect();
                // (start, end) 全序，避免同起点时输出顺序依赖 HashMap 迭代顺序
                annotations.sort_unstable_by_key(|&(&(start, end), _)| (start, end));

                for (&(start, end), pattern) in annotations {
                    // pattern is `(motif)N`; DNA motifs never contain parentheses.
                    let motif = pattern_motif(pattern);
                    let copies = (end - start) / motif.len();
                    writeln!(
                        &mut writer,
                        "{name}\t.\t.\t{}\t{end}\t.\t.\t.\tNote=({motif}){copies},{}",
                        start + 1, // GFF3 start is 1-based; end stays 0-based like tr-finder
                        &seq[start..end]
                    )?;
                }
            }
            Scenario::Called => {
                // 命中区间按参数扩区（边界 clamp 到 [0, seq.len()]），重叠合并后输出
                let mut regions: Vec<(usize, usize)> = res
                    .get(name)
                    .into_iter()
                    .flat_map(|r| r.keys().copied())
                    .collect();
                if cli.extend_ratio.is_none() {
                    expand_regions(&mut regions, cli.extend_left, cli.extend_right, seq.len());
                } else {
                    for region in &mut regions {
                        let (left, right) = extend_amounts(cli, region.1 - region.0);
                        *region = expand_one(*region, left, right, seq.len());
                    }
                }
                let regions = merge_regions(regions);

                for (start, end) in regions {
                    writeln!(
                        &mut writer,
                        "{name}\t.\t.\t{}\t{end}\t.\t.\t.\t{}",
                        start + 1, // GFF3 start is 1-based; end stays 0-based like tr-finder
                        &seq[start..end]
                    )?;
                }
            }
        }
    }

    writer.flush()?;
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    if let Err(e) = tr_finder(&cli) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::{Algorithm, Cli, Scenario, build_spec};
    use clap::Parser;
    use hp_tr_finder::{Algorithm as ApiAlgorithm, SpecMode, create_finder};

    /// Construct a Cli from an argv slice (program name + args).
    fn cli_from(args: &[&str]) -> Cli {
        Cli::parse_from(std::iter::once("hp_tr_finder").chain(args.iter().copied()))
    }

    #[test]
    fn extend_amounts_semantics() {
        // 默认使用 extLeft/extRight
        let cli = cli_from(&[
            "called",
            "t.fa",
            "--unitAndRepeats",
            "2-2",
            "--extLeft",
            "3",
            "--extRight",
            "5",
        ]);
        assert_eq!(super::extend_amounts(&cli, 10), (3, 5));

        // extRatio 优先于 extLeft/extRight：10bp 区域 * 0.5 → 左右各 5
        let cli = cli_from(&[
            "called",
            "t.fa",
            "--unitAndRepeats",
            "2-2",
            "--extLeft",
            "3",
            "--extRatio",
            "0.5",
        ]);
        assert_eq!(super::extend_amounts(&cli, 10), (5, 5));

        // extMax 封顶
        let cli = cli_from(&[
            "called",
            "t.fa",
            "--unitAndRepeats",
            "2-2",
            "--extRatio",
            "0.5",
            "--extMax",
            "3",
        ]);
        assert_eq!(super::extend_amounts(&cli, 10), (3, 3));
        assert_eq!(super::extend_amounts(&cli, 4), (2, 2));
    }

    #[test]
    fn missing_spec_is_an_error() {
        let cli = cli_from(&["ref", "t.fa"]);
        let err = build_spec(&cli).unwrap_err();
        assert!(err.contains("must specify"), "unexpected error: {err}");
    }

    #[test]
    fn both_specs_conflict_at_clap_level() {
        let args = [
            "hp_tr_finder",
            "ref",
            "t.fa",
            "--unitAndRepeats",
            "1-2",
            "--motifAndRepeats",
            "A-2",
        ];
        let Err(err) = Cli::try_parse_from(args) else {
            panic!("expected a clap conflict error");
        };
        // clap group="spec": the two options cannot be used together.
        assert!(err.to_string().contains("cannot be used with"));
    }

    /// 写一个临时 FASTA，跑完整 CLI 流程，返回去除 `#` 头后的 GFF 行。
    /// 临时文件名带原子递增序号：测试并行运行时同 tag 的多次调用互不覆盖。
    fn run_on_seq(tmp_tag: &str, seq: &str, scenario: &str, args: &[&str]) -> Vec<String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let unique = SEQ.fetch_add(1, Ordering::Relaxed);

        let dir = std::env::temp_dir();
        let stem = format!(
            "hp_tr_finder_test_{}_{unique}_{tmp_tag}",
            std::process::id()
        );
        let fa = dir.join(format!("{stem}.fa"));
        let out = dir.join(format!("{stem}.gff"));
        std::fs::write(&fa, format!(">t1\n{seq}\n")).unwrap();

        let mut argv = vec![scenario, fa.to_str().unwrap(), "-o", out.to_str().unwrap()];
        argv.extend_from_slice(args);
        let cli = cli_from(&argv);
        super::tr_finder(&cli).unwrap();

        let content = std::fs::read_to_string(&out).unwrap();
        let _ = std::fs::remove_file(&fa);
        let _ = std::fs::remove_file(&out);
        content
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect()
    }

    #[test]
    fn called_scenario_extends_and_merges_regions() {
        // (ATG)6 at [10,28), (TGCA)5 at [34,54)
        let seq = "ACGTACGTAAATGATGATGATGATGATGNNNNNNTGCATGCATGCATGCATGCA";

        // extLeft/extRight 3：两端各扩 3bp，[7,31) 与 [31,57) 相邻合并为 [7,57)
        let lines = run_on_seq(
            "called_ext",
            seq,
            "called",
            &[
                "--unitAndRepeats",
                "2-5,3-4,4-4",
                "--extLeft",
                "3",
                "--extRight",
                "3",
            ],
        );
        assert_eq!(lines.len(), 1, "unexpected output: {lines:?}");
        let cols: Vec<_> = lines[0].split('\t').collect();
        // 右端扩区 clamp 到序列末尾（本例 seq.len() == 54）
        assert_eq!(
            (cols[3], cols[4]),
            ("8", "54"),
            "unexpected line: {}",
            lines[0]
        );
        assert_eq!(cols[8], &seq[7..54]);

        // extRatio 0.5 + extMax 4：18bp/20bp 区域各扩 9/10bp，被 extMax 封顶到 4
        let lines = run_on_seq(
            "called_ratio",
            seq,
            "called",
            &[
                "--unitAndRepeats",
                "2-5,3-4,4-4",
                "--extRatio",
                "0.5",
                "--extMax",
                "4",
            ],
        );
        assert_eq!(lines.len(), 1, "unexpected output: {lines:?}");
        let cols: Vec<_> = lines[0].split('\t').collect();
        assert_eq!(
            (cols[3], cols[4]),
            ("7", "54"),
            "unexpected line: {}",
            lines[0]
        );
        assert_eq!(cols[8], &seq[6..54]);
    }

    #[test]
    fn ref_scenario_dedups_rotations_and_keeps_simplified_motif() {
        // (ATG)6 的旋转 (TGA)/(GAT) 应被去除，只留一条
        let lines = run_on_seq(
            "ref_dedup",
            "ACGTACGTAAATGATGATGATGATGATG",
            "ref",
            &["--unitAndRepeats", "2-5,3-4,4-4"],
        );
        assert_eq!(lines.len(), 1, "unexpected output: {lines:?}");
        assert!(
            lines[0].ends_with("Note=(ATG)6,ATGATGATGATGATGATG"),
            "{}",
            lines[0]
        );

        // 显式非最简 motif 化简后按最简形式报告
        let lines = run_on_seq(
            "ref_simplify",
            "NNNNNNNNNNGTGTGTGTGTGT",
            "ref",
            &["--motifAndRepeats", "GTGT-3"],
        );
        assert_eq!(lines.len(), 1, "unexpected output: {lines:?}");
        assert!(
            lines[0].ends_with("Note=(GT)6,GTGTGTGTGTGT"),
            "{}",
            lines[0]
        );
    }

    #[test]
    fn dedup_nested_flag_defaults_false_and_parses() {
        let cli = cli_from(&["ref", "t.fa", "--unitAndRepeats", "1-3"]);
        assert!(!cli.dedup_nested);

        let cli = cli_from(&["ref", "t.fa", "--unitAndRepeats", "1-3", "--dedupNested"]);
        assert!(cli.dedup_nested);
    }

    #[test]
    fn ref_scenario_dedup_nested_flag_removes_nested_hp() {
        // (GAAA)4 内部每个单元的 AAA 产出一条 (A)3；默认保留嵌套，开 flag 后只留外层
        let seq = "GAAAGAAAGAAAGAAA";
        let lines = run_on_seq(
            "ref_nested_off",
            seq,
            "ref",
            &["--unitAndRepeats", "1-3,4-3"],
        );
        assert_eq!(lines.len(), 5, "unexpected output: {lines:?}");

        let lines = run_on_seq(
            "ref_nested_on",
            seq,
            "ref",
            &["--unitAndRepeats", "1-3,4-3", "--dedupNested"],
        );
        assert_eq!(lines.len(), 1, "unexpected output: {lines:?}");
        assert!(
            lines[0].ends_with("Note=(GAAA)4,GAAAGAAAGAAAGAAA"),
            "{}",
            lines[0]
        );
    }

    #[test]
    fn scenario_value_enum_parses() {
        assert!(matches!(cli_from(&["ref", "t.fa"]).scenario, Scenario::Ref));
        assert!(matches!(
            cli_from(&["called", "t.fa"]).scenario,
            Scenario::Called
        ));
    }

    #[test]
    fn algorithm_defaults_to_kmer_and_parses() {
        let cli = cli_from(&["ref", "t.fa", "--unitAndRepeats", "1-3"]);
        assert!(matches!(cli.algorithm, Algorithm::Kmer));

        let cli = cli_from(&[
            "ref",
            "t.fa",
            "--unitAndRepeats",
            "1-3",
            "--algorithm",
            "regex",
        ]);
        assert!(matches!(cli.algorithm, Algorithm::Regex));

        let cli = cli_from(&[
            "ref",
            "t.fa",
            "--unitAndRepeats",
            "1-3",
            "--algorithm",
            "kmer",
        ]);
        assert!(matches!(cli.algorithm, Algorithm::Kmer));
    }

    #[test]
    fn unit_spec_builds_units() {
        let cli = cli_from(&["ref", "t.fa", "--unitAndRepeats", "1-3,2-2,6-4"]);
        match build_spec(&cli).unwrap().mode().clone() {
            SpecMode::Units(units) => assert_eq!(units, vec![(1, 3), (2, 2), (6, 4)]),
            other => panic!("expected Units, got {other:?}"),
        }
    }

    #[test]
    fn kmer_rejects_unit_above_six_regex_accepts() {
        // 同样的 spec：kmer 算法报错（提示改用 regex），regex 算法合法
        let cli = cli_from(&["ref", "t.fa", "--unitAndRepeats", "1-3,7-2"]);
        let spec = build_spec(&cli).unwrap();
        let err = create_finder(ApiAlgorithm::Kmer, spec.clone()).unwrap_err();
        assert!(
            err.to_string().contains("unit 1-6") && err.to_string().contains("--algorithm regex"),
            "unexpected error: {err}"
        );
        assert!(create_finder(ApiAlgorithm::Regex, spec).is_ok());
    }

    #[test]
    fn motif_spec_simplifies() {
        let cli = cli_from(&["ref", "t.fa", "--motifAndRepeats", "GTGT-3,AT-2"]);
        match build_spec(&cli).unwrap().mode().clone() {
            SpecMode::Motifs(mut motifs) => {
                motifs.sort();
                // GTGT-3 化简为 GT-6；AT 保持 AT-2
                assert_eq!(motifs, vec![("AT".to_string(), 2), ("GT".to_string(), 6)]);
            }
            other => panic!("expected Motifs, got {other:?}"),
        }
    }

    /// kmer 与 regex 两算法在同一序列、同一参数下输出必须一致。
    fn assert_kmer_regex_agree(seq: &str, scenario: &str, args: &[&str]) {
        let mut kmer_args = vec!["--algorithm", "kmer"];
        kmer_args.extend_from_slice(args);
        let kmer = run_on_seq("agree_kmer", seq, scenario, &kmer_args);

        let mut regex_args = vec!["--algorithm", "regex"];
        regex_args.extend_from_slice(args);
        let regex = run_on_seq("agree_regex", seq, scenario, &regex_args);

        assert_eq!(kmer, regex, "kmer vs regex mismatch on {seq}");
    }

    #[test]
    fn kmer_regex_agree_on_rotation() {
        // (ATG)6 旋转去重后只留一条
        assert_kmer_regex_agree(
            "ACGTACGTAAATGATGATGATGATGATG",
            "ref",
            &["--unitAndRepeats", "2-5,3-4,4-4"],
        );
    }

    #[test]
    fn kmer_regex_agree_on_nested_and_flag() {
        // (GAAA)4 + 嵌套同聚物：开/关 --dedupNested 均一致
        let seq = "GAAAGAAAGAAAGAAA";
        assert_kmer_regex_agree(seq, "ref", &["--unitAndRepeats", "1-3,4-3"]);
        assert_kmer_regex_agree(
            seq,
            "ref",
            &["--unitAndRepeats", "1-3,4-3", "--dedupNested"],
        );
    }

    #[test]
    fn kmer_regex_agree_on_adjacent_and_n() {
        // 相邻同聚物链 + 含 N 断链序列
        let seq = format!(
            "{}{}{}NNNN{}{}",
            "A".repeat(6),
            "C".repeat(10),
            "T".repeat(5),
            "GT".repeat(4),
            "AC".repeat(5)
        );
        assert_kmer_regex_agree(&seq, "ref", &["--unitAndRepeats", "1-3,2-3,3-3"]);
    }

    #[test]
    fn kmer_regex_agree_on_motif_mode() {
        // motif 模式（含非最简 motif 化简）两算法一致
        assert_kmer_regex_agree(
            "NNNNNNNNNNGTGTGTGTGTGT",
            "ref",
            &["--motifAndRepeats", "GTGT-3"],
        );
        assert_kmer_regex_agree(
            "ACGTACGTACGTAAACGT",
            "ref",
            &["--motifAndRepeats", "ATG-2,A-3"],
        );
    }

    #[test]
    fn kmer_regex_agree_on_called_scenario() {
        // called 场景扩区 + 合并行为一致
        let seq = "ACGTACGTAAATGATGATGATGATGATGNNNNNNTGCATGCATGCATGCATGCA";
        assert_kmer_regex_agree(
            seq,
            "called",
            &[
                "--unitAndRepeats",
                "2-5,3-4,4-4",
                "--extLeft",
                "3",
                "--extRight",
                "3",
            ],
        );
    }

    #[test]
    fn kmer_regex_agree_on_period_non_dividing_motif() {
        // ACGAC（周期 3 不整除 5）纯串联：正则与链式判定均应命中
        let seq = "ACGAC".repeat(3);
        assert_kmer_regex_agree(&seq, "ref", &["--unitAndRepeats", "5-3"]);
    }
}
