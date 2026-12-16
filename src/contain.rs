use crate::cmdline::{ContainArgs, ProfileArgs};
use crate::constants::Hash;
use anyhow::{anyhow, Context, Result};
use fxhash::FxHashMap;
use rayon::prelude::*;
use std::collections::HashMap;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufReader, Write};
use std::sync::Arc;
use std::sync::Mutex;

use crate::extract::GenomeSketch;
pub use crate::extract::{
    ani_from_containment_one_mismatch, ani_from_containment_one_mismatch_err,
    one_mismatch_canonical_hashes, read_syldb, SyldbEntry, SylspEntry, TagHash,
};
use crate::sketch::SequencesSketch;

pub mod output;

pub mod reassignment;

use self::reassignment::*;

pub mod species;

use self::species::*;

pub mod profile_runner;

use self::profile_runner::profile as run_profile;

pub mod ani;

use self::ani::*;

use self::output::{
    create_multi_writer, print_header, print_result, write_abundance_matrix,
    write_species_abundance_matrix,
};

// 内存监控和限制功能 - 采用 sylph 的真正实现
// pub fn check_vram_and_block(max_ram: usize, file: &str) {
//     if let Some(usage) = memory_stats() {
//         let mut gb_usage_curr = usage.virtual_mem as f64 / 1_000_000_000 as f64;
//         if (max_ram as f64) < gb_usage_curr {
//             eprintln!("Max memory reached. Blocking processing for {}. Curr memory {:.2} GB, max mem {} GB",
//                      file, gb_usage_curr, max_ram);
//         }
//         while (max_ram as f64) < gb_usage_curr {
//             let five_second = Duration::from_secs(1);
//             thread::sleep(five_second);
//             if let Some(usage) = memory_stats() {
//                 gb_usage_curr = usage.virtual_mem as f64 / 1_000_000_000 as f64;
//                 if (max_ram as f64) >= gb_usage_curr {
//                     eprintln!("Processing for {} freed", file);
//                 }
//             } else {
//                 break;
//             }
//         }
//     }
// }

// 定义分类学信息结构体
#[derive(Debug, Clone, Default)]
pub struct TaxonomyInfo {
    pub kingdom: String, // d__
    pub phylum: String,  // p__
    pub class: String,   // c__
    pub order: String,   // o__
    pub family: String,  // f__
    pub genus: String,   // g__
    pub species: String, // s__
}

impl TaxonomyInfo {
    pub fn from_gtdb_string(gtdb_str: &str) -> Result<Self> {
        let mut taxonomy = TaxonomyInfo::default();

        for part in gtdb_str.split(';') {
            let part = part.trim();
            for (prefix, rank) in [
                ("d__", &mut taxonomy.kingdom),
                ("p__", &mut taxonomy.phylum),
                ("c__", &mut taxonomy.class),
                ("o__", &mut taxonomy.order),
                ("f__", &mut taxonomy.family),
                ("g__", &mut taxonomy.genus),
                ("s__", &mut taxonomy.species),
            ] {
                if let Some(value) = part.strip_prefix(prefix) {
                    *rank = value.to_string();
                    break;
                }
            }
        }

        Ok(taxonomy)
    }

    pub fn get_species_key(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}|{}|{}",
            self.kingdom,
            self.phylum,
            self.class,
            self.order,
            self.family,
            self.genus,
            self.species
        )
    }
}

// 物种级别的丰度结果 - 使用 Arc 共享 TaxonomyInfo
#[derive(Debug, Clone)]
pub struct SpeciesAbundanceResult {
    pub taxonomy: Arc<TaxonomyInfo>,
    pub sample_abundances: FxHashMap<String, f64>, // sample_id -> abundance
    pub total_tags: usize,
    pub genome_count: usize, // 该物种包含的genome数量
    pub reads_count: usize,  // 该物种的总 reads 数 (S)
    pub gscore: f64,         // G-score = sqrt(reads_count * total_tags)
}

// 定义比对结果结构
#[derive(Debug, Clone)]
pub struct QueryResult {
    pub sample_file: String,
    pub genome_file: String,
    pub adjusted_ani: f64,
    pub eff_cov: f64,
    pub ani_percentile: (f64, f64),
    pub eff_lambda: f64,
    pub lambda_percentile: (f64, f64),
    pub median_cov: f64,
    pub mean_cov_geq1: f64,
    pub containment_ind: String,
    pub naive_ani: f64,
    pub contig_name: String,
    pub ref_tags: usize,
    pub shared_tags: usize,
    pub query_tags: usize,
    pub taxonomic_abundance: f64,
    pub sequence_abundance: f64,
}

// 新增基因组级别的结果结构体
#[derive(Debug, Clone)]
pub struct GenomeProfileResult {
    pub genome_id: String,
    pub sample_id: String, // 这个字段将存储实际的样本来源（如 sample1, sample4 等）
    pub file_path: String, // 新增字段，存储文件路径
    pub adjusted_ani: f64,
    pub taxonomic_abundance: f64,
    pub sequence_abundance: f64,
    pub common_tags: usize,
    pub total_tags: usize,
    pub eff_cov: f64,
    /// anchor 覆盖置信度（v2 数据库带位置索引时计算；旧库/sketch 模式为 None）
    pub anchor: Option<AnchorConfidence>,
}

/// anchor 覆盖置信度指标：命中 tag 在参考基因组坐标上的分布特征。
/// 基于 TGT（Tag–Gap–Tag）思想：2bRAD tag 是固定位置的锚点，真实存在的基因组
/// 其命中锚点应大致均匀地散布全基因组；局部扎堆的命中提示假阳性
/// （如水平转移区域或局部相似），此时 breadth 低、gap_cv / max_gap_frac 高。
#[derive(Debug, Clone)]
pub struct AnchorConfidence {
    /// 命中的锚点数
    pub covered: usize,
    /// 命中锚点的跨度占基因组长度的比例（0–1，越大越可信）
    pub breadth: f64,
    /// 相邻命中锚点间距的变异系数（CV）。均匀随机 ≈ 1，明显 >1 提示扎堆。
    /// 命中锚点 <3 时无法估计，为 None。
    pub gap_cv: Option<f64>,
    /// 最大未覆盖区域（含两端边缘空档）占基因组长度的比例（越小越好）
    pub max_gap_frac: f64,
}

// 阈值（对齐 sylph 默认值）
const MIN_ANI: f64 = 90.0; // sylph query 默认 (was 95)
const PROFILE_MIN_ANI: f64 = 95.0; // sylph profile 默认 (was 97)
pub const MIN_TAGS_FOR_GENOME: usize = 50; // 基因组最小标签数 (sylph min_number_kmers)
pub const MIN_SHARED_TAGS_FOR_PROFILE: usize = 100; // 覆盖度校正后报告一个基因组所需的最小共享 tag 数；防止极低 tag 数下的虚假优势调用
/// Winner-take-all 过度剥离保护阈值（v2，按 CAMI2 143k 基因组库实测调紧）：
/// 仅当某基因组重分配后**存活**的命中 tag 比例 ≤ 此值（近乎全灭）才考虑保护。
/// v1 用"丢失 >50%"做触发，在密集库上非特异 —— 普通菌株簇的输家也会丢一半 tag，
/// 导致 ~44k 基因组/样本被保护、precision 崩塌（0.69→0.25）。真阳性湮灭的特征是
/// **近全灭**（实测 2312/2312、7326/7327、1555→0、462→1），故改为存活率 ≤5%。
const REASSIGN_PROTECT_SURVIVAL_FRAC: f64 = 0.05;
/// 保护还要求初始共享 tag 数 ≥ 此值（强初始证据）。有效下限为
/// max(REASSIGN_PROTECT_MIN_INITIAL_TAGS, min_shared_tags)。初始证据弱的基因组
/// 即使被全灭也不保护 —— 它们更可能是低质量匹配而非被误杀的真阳性。
const REASSIGN_PROTECT_MIN_INITIAL_TAGS: usize = 100;
// 2bRAD tag 长度，用作 containment->ANI 的指数。BcgI=32；理想情况下应随酶/数据库存储。
const K: f64 = 32.0;

// sylph 覆盖度校正参数（来自 sylph constants.rs / inference.rs）
const SAMPLE_SIZE_CUTOFF: usize = 25; // 估计 lambda 所需的最小非零覆盖点数
const MEDIAN_ANI_THRESHOLD: f64 = 2.0; // 中位覆盖 > 此值时朴素 ANI 已足够准确
const MIN_COUNT_CORRECT: f64 = 3.0; // sylph ratio_lambda 的 min_count_correct 默认值

pub fn query(args: ContainArgs) -> Result<()> {
    if args.threads == 0 {
        return Err(anyhow!("--threads must be greater than 0"));
    }
    if let Some(minimum_ani) = args.minimum_ani {
        if !(0.0..=100.0).contains(&minimum_ani) {
            return Err(anyhow!("--minimum-ani must be between 0 and 100"));
        }
    }
    if args.mismatch > 1 {
        return Err(anyhow!("--mismatch must be 0 or 1"));
    }

    // sketch 模式下 mismatch 需要 tag 序列生成 1-mismatch 邻居，而 k-mer sketch 不存序列。
    if args.sketch_mode && args.mismatch != 0 {
        return Err(anyhow!(
            "--sketch-mode requires --mismatch 0: k-mer sketches (.db/.sp) do not store tag sequences, so 1-mismatch neighbor generation is impossible"
        ));
    }

    // 首先测试文件格式
    let db_files: Vec<_> = args.files.iter().filter(|f| f.ends_with(".db")).collect();

    let sample_files: Vec<_> = args.files.iter().filter(|f| f.ends_with(".sp")).collect();

    if db_files.is_empty() {
        return Err(anyhow!("No .db files found in input files"));
    }

    if sample_files.is_empty() {
        return Err(anyhow!("No .sp files found in input files"));
    }

    // 创建输出写入器
    let writer = Arc::new(Mutex::new(create_multi_writer(&args.out_file_name)?));

    // 打印表头（只打印一次）
    print_header(&writer)?;

    // 并行处理所有数据库文件
    for db_path in db_files {
        eprintln!("Processing database file: {}", db_path);

        // 读取数据库文件
        let db_file = File::open(db_path)
            .with_context(|| format!("Failed to open database file: {}", db_path))?;
        let db_reader = BufReader::new(db_file);
        let db_entries: Vec<SyldbEntry> = if args.sketch_mode {
            // sketch 模式：.db 是 Vec<GenomeSketch>，逐条适配成 SyldbEntry
            let genome_sketches: Vec<GenomeSketch> = bincode::deserialize_from(db_reader)
                .with_context(|| format!("Failed to deserialize sketch database file (--sketch-mode expects Vec<GenomeSketch>): {}", db_path))?;
            genome_sketches
                .iter()
                .map(genome_sketch_to_syldb_entry)
                .collect()
        } else {
            read_syldb(db_reader)
                .with_context(|| format!("Failed to deserialize database file: {}", db_path))?
        };
        // 关键：按基因组聚合所有 contig（去重 tag），避免逐 contig 碎片化
        let db_entries = aggregate_db_by_genome(db_entries);

        eprintln!(
            "Found {} genomes in database (after aggregating contigs)",
            db_entries.len()
        );
        let db_enzyme = detect_db_enzyme(&db_entries);
        if let Some(enzyme) = &db_enzyme {
            eprintln!("Database enzyme: {}", enzyme);
        }
        ensure_tag_seqs_for_mismatch(&db_entries, args.mismatch)?;

        // 并行处理所有样本文件
        sample_files
            .par_iter()
            .try_for_each(|sample_path| -> Result<()> {
                eprintln!("Processing sample file: {}", sample_path);

                // sketch 模式：.sp 是 SequencesSketch（或合并的 Vec<SequencesSketch>），
                // 直接借用 kmer_counts，不展开成逐条观测。
                if args.sketch_mode {
                    let sketches = load_sequences_sketches(sample_path)?;
                    for sketch in &sketches {
                        if sketch.kmer_counts.is_empty() {
                            eprintln!(
                                "Warning: Sample sketch {} in {} has no k-mers",
                                sketch.file_name, sample_path
                            );
                            continue;
                        }
                        let sample_enzyme = sketch_enzyme_tag(sketch.c, sketch.k);
                        check_enzyme_compat(
                            db_enzyme.as_deref(),
                            Some(&sample_enzyme),
                            args.allow_enzyme_mismatch,
                            sample_path,
                        )?;

                        let (sample_source, sample_counts, total_sample_tags) =
                            sketch_sample_view(sketch);
                        eprintln!(
                            "Sample {}: {} distinct k-mers, {} total observations",
                            sample_source,
                            sample_counts.len(),
                            total_sample_tags
                        );
                        let error_rate = sample_error_rate(
                            &db_entries,
                            sample_counts,
                            args.mismatch,
                            args.read_error_rate,
                            args.no_error_correction,
                            None,
                        );

                        // 对每个基因组进行比对（par_iter 保序 collect，输出行序不变）
                        let results: Vec<QueryResult> = db_entries
                            .par_iter()
                            .filter_map(|db_entry| {
                                let covs: Vec<u32> = db_entry
                                    .tags
                                    .iter()
                                    .enumerate()
                                    .filter_map(|(i, t)| {
                                        let seq = db_entry.tag_seqs.as_ref().and_then(|v| v.get(i));
                                        lookup_tag_coverage_regen(
                                            *t,
                                            seq,
                                            sample_counts,
                                            args.mismatch,
                                        )
                                    })
                                    .collect();

                                // 覆盖度校正后的 ANI 统计
                                let mut result = calculate_statistics(
                                    covs,
                                    &db_entry.tag_lengths,
                                    total_sample_tags,
                                    db_entry.tags.len(),
                                    args.mismatch,
                                    error_rate,
                                );
                                result.sample_file = sample_source.clone();
                                result.genome_file = db_path.to_string();
                                result.contig_name = db_entry.sequence_id.clone();

                                // 应用过滤条件
                                if filter_results(&result, args.minimum_ani, args.min_tags_genome) {
                                    Some(result)
                                } else {
                                    None
                                }
                            })
                            .collect();
                        for result in &results {
                            print_result(result, &writer)?;
                        }
                    }
                    return Ok(());
                }

                let sample_file = File::open(sample_path)
                    .with_context(|| format!("Failed to open sample file: {}", sample_path))?;
                let sample_reader = BufReader::new(sample_file);
                let sample_entries: Vec<SylspEntry> = bincode::deserialize_from(sample_reader)
                    .with_context(|| {
                        format!("Failed to deserialize sample file: {}", sample_path)
                    })?;

                eprintln!("Found {} entries in sample", sample_entries.len());

                // 检查样本数据的有效性
                if sample_entries.is_empty() {
                    eprintln!("Warning: Sample {} has no tags", sample_path);
                    return Ok(());
                }

                // 酶集合一致性检查（DB vs 样本 sketch）
                check_enzyme_compat(
                    db_enzyme.as_deref(),
                    detect_sample_enzyme(&sample_entries).as_deref(),
                    args.allow_enzyme_mismatch,
                    sample_path,
                )?;

                // 统计样本中每个 tag 的覆盖度（重数），用于覆盖度校正
                let sample_counts = sample_tag_counts(&sample_entries);
                let total_sample_tags = sample_entries.len();
                eprintln!("Total tags in sample: {}", total_sample_tags);
                let error_rate = sample_error_rate(
                    &db_entries,
                    &sample_counts,
                    args.mismatch,
                    args.read_error_rate,
                    args.no_error_correction,
                    None,
                );

                // 对每个基因组进行比对（par_iter 保序 collect，输出行序不变）
                let results: Vec<QueryResult> = db_entries
                    .par_iter()
                    .filter_map(|db_entry| {
                        // 命中 tag 的覆盖度向量（支持 ≤1 mismatch）
                        let covs: Vec<u32> = db_entry
                            .tags
                            .iter()
                            .enumerate()
                            .filter_map(|(i, t)| {
                                let seq = db_entry.tag_seqs.as_ref().and_then(|v| v.get(i));
                                lookup_tag_coverage_regen(*t, seq, &sample_counts, args.mismatch)
                            })
                            .collect();

                        // 覆盖度校正后的 ANI 统计
                        let mut result = calculate_statistics(
                            covs,
                            &db_entry.tag_lengths,
                            total_sample_tags,
                            db_entry.tags.len(),
                            args.mismatch,
                            error_rate,
                        );
                        result.sample_file = sample_path.to_string();
                        result.genome_file = db_path.to_string();
                        result.contig_name = db_entry.sequence_id.clone();

                        // 应用过滤条件
                        if filter_results(&result, args.minimum_ani, args.min_tags_genome) {
                            Some(result)
                        } else {
                            None
                        }
                    })
                    .collect();
                for result in &results {
                    print_result(result, &writer)?;
                }
                Ok(())
            })?;
    }

    Ok(())
}

// Per-sample comparison against the cached, genome-aggregated database — the core of
// query_single_file_with_cached_db. Shared by the 2bRAD path (counts built from
// SylspEntry lists via sample_tag_counts_ref) and the sketch path (counts borrowed
// directly from SequencesSketch::kmer_counts).
#[allow(clippy::too_many_arguments)]
fn query_one_sample_with_cached_db(
    sample_source: &str,
    sample_counts: &FxHashMap<Hash, u32>,
    total_sample_tags: usize,
    db_path: &str,
    cached_db_entries: &[SyldbEntry],
    min_ani: f64,
    mismatch: usize,
    min_shared_tags: usize,
    min_tags_genome: usize,
    error_rate: f64, // 由编排层按样本源算好一次，下传复用
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> Vec<QueryResult> {
    // 并行处理每个基因组（已按基因组聚合）进行比对
    cached_db_entries
        .par_iter()
        .enumerate()
        .filter_map(|(entry_idx, db_entry)| {
            // 基因组太小/太碎则跳过（sylph min_number_kmers）
            if db_entry.tags.len() < min_tags_genome {
                return None;
            }

            let covs: Vec<u32> = db_entry
                .tags
                .iter()
                .enumerate()
                .filter_map(|(i, t)| {
                    if let Some(cache) = neighbor_cache {
                        lookup_tag_coverage(*t, cache.get(entry_idx, i), sample_counts, mismatch)
                    } else {
                        // 无缓存路径（query / sketch 模式）：保持原来的现算行为
                        let seq = db_entry.tag_seqs.as_ref().and_then(|v| v.get(i));
                        lookup_tag_coverage_regen(*t, seq, sample_counts, mismatch)
                    }
                })
                .collect();

            let mut result = calculate_statistics(
                covs,
                &db_entry.tag_lengths,
                total_sample_tags,
                db_entry.tags.len(),
                mismatch,
                error_rate,
            );
            result.sample_file = sample_source.to_string();
            result.genome_file = db_path.to_string();
            result.contig_name = db_entry.sequence_id.clone();

            // 应用profile专用的过滤条件
            if filter_results_for_profile(&result, Some(min_ani), min_shared_tags, min_tags_genome)
            {
                Some(result)
            } else {
                None
            }
        })
        .collect()
}

// 内部函数：使用缓存的数据库数据进行查询 - 优化大文件读取
#[allow(clippy::too_many_arguments)]
fn query_single_file_with_cached_db(
    sample_path: &str,
    db_path: &str,
    cached_db_entries: &[SyldbEntry],
    cached_sample_entries: &FxHashMap<String, Vec<SylspEntry>>,
    min_ani: f64,
    mismatch: usize,
    min_shared_tags: usize,
    min_tags_genome: usize,
    error_rates: &FxHashMap<String, f64>, // 每个样本源一次，由编排层算好下传
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> Result<Vec<QueryResult>> {
    eprintln!(
        "Processing sample file with cached database: {}",
        sample_path
    );

    // 从缓存中获取样本数据
    let sample_entries = cached_sample_entries
        .get(sample_path)
        .ok_or_else(|| anyhow!("Sample file not found in cache: {}", sample_path))?;

    eprintln!("Found {} entries in sample", sample_entries.len());

    // 检查样本数据的有效性
    if sample_entries.is_empty() {
        eprintln!("Warning: Sample {} has no tags", sample_path);
        return Ok(Vec::new());
    }

    // 按样本源分组 - 这是关键：处理合并文件中的多个样本
    let mut sample_groups: FxHashMap<String, Vec<&SylspEntry>> = FxHashMap::default();
    for entry in sample_entries {
        sample_groups
            .entry(entry.sample_source.clone())
            .or_default()
            .push(entry);
    }

    eprintln!(
        "Found {} different sample sources in file: {:?}",
        sample_groups.len(),
        sample_groups.keys().collect::<Vec<_>>()
    );

    // 并行处理每个样本组，然后合并结果
    let mut all_results: Vec<QueryResult> = sample_groups
        .par_iter()
        .flat_map(|(sample_source, entries)| {
            eprintln!(
                "Processing sample source: {} with {} entries",
                sample_source,
                entries.len()
            );

            // 统计样本中每个 tag 的覆盖度（重数）
            let sample_counts = sample_tag_counts_ref(entries);
            let error_rate = error_rates
                .get(sample_source.as_str())
                .copied()
                .unwrap_or(0.0);
            query_one_sample_with_cached_db(
                sample_source,
                &sample_counts,
                entries.len(),
                db_path,
                cached_db_entries,
                min_ani,
                mismatch,
                min_shared_tags,
                min_tags_genome,
                error_rate,
                neighbor_cache,
            )
        })
        .collect();

    // 按ANI排序（参考sylph的排序机制）
    all_results.sort_by(|a, b| {
        b.adjusted_ani
            .total_cmp(&a.adjusted_ani)
            .then_with(|| a.sample_file.cmp(&b.sample_file))
            .then_with(|| a.genome_file.cmp(&b.genome_file))
            .then_with(|| a.contig_name.cmp(&b.contig_name))
    });

    eprintln!(
        "Generated {} results for file {}",
        all_results.len(),
        sample_path
    );
    Ok(all_results)
}

// 添加新的公共函数用于单个文件的查询（保持原有接口不变）
pub fn query_single_file(
    sample_path: &str,
    db_path: &str,
    min_ani: f64,
    mismatch: usize,
    min_tags_genome: usize,
) -> Result<Vec<QueryResult>> {
    eprintln!("Processing database file: {}", db_path);

    // 读取数据库文件
    let db_file = File::open(db_path)
        .with_context(|| format!("Failed to open database file: {}", db_path))?;
    let db_reader = BufReader::new(db_file);
    let db_entries: Vec<SyldbEntry> = read_syldb(db_reader)
        .with_context(|| format!("Failed to deserialize database file: {}", db_path))?;

    eprintln!("Found {} entries in database", db_entries.len());
    if let Some(enzyme) = detect_db_enzyme(&db_entries) {
        eprintln!("Database enzyme: {}", enzyme);
    }

    // 读取样本文件 - 优化大文件读取
    let sample_file = File::open(sample_path)
        .with_context(|| format!("Failed to open sample file: {}", sample_path))?;
    let sample_reader = BufReader::with_capacity(100_000_000, sample_file); // 100MB 缓冲区
    let sample_entries: Vec<SylspEntry> = bincode::deserialize_from(sample_reader)
        .with_context(|| format!("Failed to deserialize sample file: {}", sample_path))?;

    eprintln!("Found {} entries in sample", sample_entries.len());

    // 检查样本数据的有效性
    if sample_entries.is_empty() {
        eprintln!("Warning: Sample {} has no tags", sample_path);
        return Ok(Vec::new());
    }

    // 酶集合一致性检查（无 CLI 上下文：严格模式）
    check_enzyme_compat(
        detect_db_enzyme(&db_entries).as_deref(),
        detect_sample_enzyme(&sample_entries).as_deref(),
        false,
        sample_path,
    )?;

    // 按样本源分组
    let mut sample_groups: FxHashMap<String, Vec<&SylspEntry>> = FxHashMap::default();
    for entry in &sample_entries {
        sample_groups
            .entry(entry.sample_source.clone())
            .or_default()
            .push(entry);
    }

    // 并行处理每个样本组，然后合并结果
    let all_results: Vec<QueryResult> = sample_groups
        .par_iter()
        .flat_map(|(sample_source, entries)| {
            // 统计样本中每个 tag 的覆盖度（重数）
            let sample_counts = sample_tag_counts_ref(entries);
            let total_sample_tags = entries.len();
            // 无 CLI 上下文：mm1 默认使用数据驱动的 e 估计
            let error_rate =
                sample_error_rate(&db_entries, &sample_counts, mismatch, None, false, None);

            // 并行处理每个基因组进行比对
            db_entries
                .par_iter()
                .filter_map(|db_entry| {
                    let covs: Vec<u32> = db_entry
                        .tags
                        .iter()
                        .enumerate()
                        .filter_map(|(i, t)| {
                            let seq = db_entry.tag_seqs.as_ref().and_then(|v| v.get(i));
                            lookup_tag_coverage_regen(*t, seq, &sample_counts, mismatch)
                        })
                        .collect();

                    let mut result = calculate_statistics(
                        covs,
                        &db_entry.tag_lengths,
                        total_sample_tags,
                        db_entry.tags.len(),
                        mismatch,
                        error_rate,
                    );
                    result.sample_file = sample_source.clone();
                    result.genome_file = db_path.to_string();
                    result.contig_name = db_entry.sequence_id.clone();

                    if filter_results(&result, Some(min_ani), min_tags_genome) {
                        Some(result)
                    } else {
                        None
                    }
                })
                .collect::<Vec<QueryResult>>()
        })
        .collect();

    Ok(all_results)
}

// 读取taxonomy文件并建立genome到分类信息的映射
pub fn profile(args: ProfileArgs) -> Result<()> {
    run_profile(args)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hash_bytes;

    #[test]
    fn test_genome_sketch_adapter_fields() {
        // Adapter must carry the k-mers over as tags, set every tag length to k,
        // derive a self-describing enzyme string, and leave sequence-bearing fields empty.
        let sketch = GenomeSketch {
            file_name: "genome1".to_string(),
            first_contig_name: "contig1".to_string(),
            gn_size: 100_000,
            c: 200,
            k: 31,
            min_spacing: 0,
            genome_kmers: vec![5, 1, 9, 1, 5, 42],
        };
        let entry = genome_sketch_to_syldb_entry(&sketch);
        assert_eq!(
            entry.tags, sketch.genome_kmers,
            "adapter keeps k-mers as-is (dedup happens downstream)"
        );
        assert_eq!(
            entry.tag_lengths,
            vec![31u8; 6],
            "every tag length must equal k"
        );
        assert_eq!(entry.sequence_id, "genome1");
        assert_eq!(entry.genome_source, "genome1");
        assert!(entry.tag_uniqueness.is_none());
        assert!(entry.tag_seqs.is_none(), "sketches store no tag sequences");
        assert_eq!(entry.enzyme, "kmer_c200_k31");

        // The same rule on the sample side makes check_enzyme_compat pass natively.
        assert!(check_enzyme_compat(
            Some(&entry.enzyme),
            Some(&sketch_enzyme_tag(200, 31)),
            false,
            "t"
        )
        .is_ok());
        // ... and hard-errors when c/k differ between DB and sample.
        assert!(check_enzyme_compat(
            Some(&entry.enzyme),
            Some(&sketch_enzyme_tag(100, 31)),
            false,
            "t"
        )
        .is_err());

        // After the standard per-genome aggregation, duplicate k-mers are deduplicated.
        let agg = aggregate_db_by_genome(vec![entry]);
        assert_eq!(agg.len(), 1);
        let mut tags = agg[0].tags.clone();
        tags.sort_unstable();
        assert_eq!(tags, vec![1, 5, 9, 42]);
        assert_eq!(agg[0].tag_lengths, vec![31u8; 4]);
        assert_eq!(agg[0].enzyme, "kmer_c200_k31");
    }

    #[test]
    fn test_sequences_sketch_view() {
        let mut kmer_counts: FxHashMap<Hash, u32> = FxHashMap::default();
        kmer_counts.insert(11, 3);
        kmer_counts.insert(22, 7);
        let sketch = SequencesSketch {
            kmer_counts,
            file_name: "sampleA.fq".to_string(),
            c: 200,
            k: 31,
            paired: false,
            sample_name: Some("sampleA".to_string()),
            mean_read_length: 150.0,
        };
        let (source, counts, total) = sketch_sample_view(&sketch);
        assert_eq!(source, "sampleA");
        assert_eq!(counts.len(), 2);
        assert_eq!(counts.get(&11), Some(&3));
        assert_eq!(
            total, 10,
            "total observations = sum of k-mer multiplicities"
        );

        // sample_name falls back to file_name when absent.
        let mut unnamed = sketch.clone();
        unnamed.sample_name = None;
        assert_eq!(sketch_sample_view(&unnamed).0, "sampleA.fq");
    }

    #[test]
    fn test_joint_ani_single_class_equals_sylph_pow() {
        // With a single length class ℓ the information-weighted least squares degenerates
        // to adj^(1/ℓ) — sylph's ANI = containment_adj^(1/k) for k-mer sketches (ℓ = k = 31).
        for &(n, d) in &[(1000usize, 1000usize), (1000, 900), (500, 250), (2000, 3)] {
            let mut classes: FxHashMap<u8, (usize, usize)> = FxHashMap::default();
            classes.insert(31u8, (n, d));
            for lambda in [None, Some(0.5), Some(2.0)] {
                let ani = joint_ani_from_classes(&classes, lambda, 0, 0.0)
                    .expect("single non-empty class must yield an ANI");
                let c = d as f64 / n as f64;
                let c_adj = match lambda {
                    Some(lam) => (c / (1.0 - (-lam).exp())).min(1.0),
                    None => c,
                };
                let expected = c_adj.powf(1.0 / 31.0);
                assert!(
                    (ani - expected).abs() < 1e-12,
                    "n={} d={} lambda={:?}: joint={} expected adj^(1/31)={}",
                    n,
                    d,
                    lambda,
                    ani,
                    expected
                );
            }
        }
    }

    #[test]
    fn test_sketch_mode_rejects_mismatch() {
        // --sketch-mode with --mismatch 1 must fail fast (before any file IO), because
        // k-mer sketches do not store tag sequences needed for neighbor generation.
        fn make_args(mismatch: usize) -> ProfileArgs {
            ProfileArgs {
                sample_file: "nonexistent.sp".to_string(),
                db_file: "nonexistent.db".to_string(),
                minimum_ani: None,
                threads: 1,
                mismatch,
                read_error_rate: None,
                no_error_correction: false,
                allow_enzyme_mismatch: false,
                out_file_name: None,
                log_path: None,
                tsv_name: "abundance_matrix.tsv".to_string(),
                taxonomy_file: None,
                gscore_threshold: 10.0,
                min_eff_coverage: 0.0,
                min_shared_tags: MIN_SHARED_TAGS_FOR_PROFILE,
                min_tags_genome: MIN_TAGS_FOR_GENOME,
                reassign_protection: false,
                sketch_mode: true,
            }
        }
        let err = profile(make_args(1)).expect_err("sketch mode + mismatch 1 must be a hard error");
        assert!(
            err.to_string().contains("--mismatch 0"),
            "error should explain the mismatch restriction, got: {}",
            err
        );

        // mismatch 0 passes the guard and fails later on the missing files instead.
        let err_ok = profile(make_args(0)).expect_err("missing files still error");
        assert!(
            !err_ok.to_string().contains("--mismatch 0"),
            "mismatch guard must not fire for --mismatch 0, got: {}",
            err_ok
        );
    }

    fn dummy_result(shared: usize, ref_tags: usize, ani: f64) -> QueryResult {
        QueryResult {
            sample_file: String::new(),
            genome_file: String::new(),
            adjusted_ani: ani,
            eff_cov: 0.0,
            ani_percentile: (0.0, 0.0),
            eff_lambda: 0.0,
            lambda_percentile: (0.0, 0.0),
            median_cov: 0.0,
            mean_cov_geq1: 0.0,
            containment_ind: String::new(),
            naive_ani: 0.0,
            contig_name: String::new(),
            ref_tags,
            shared_tags: shared,
            query_tags: 0,
            taxonomic_abundance: 0.0,
            sequence_abundance: 0.0,
        }
    }

    #[test]
    fn test_min_shared_tag_guard() {
        // A result with enough shared tags and high enough ANI should pass.
        let ok_result = dummy_result(
            MIN_SHARED_TAGS_FOR_PROFILE,
            MIN_TAGS_FOR_GENOME,
            PROFILE_MIN_ANI + 1.0,
        );
        assert!(filter_results_for_profile(
            &ok_result,
            None,
            MIN_SHARED_TAGS_FOR_PROFILE,
            MIN_TAGS_FOR_GENOME
        ));

        // A result with too few shared tags should be filtered out, even if ANI is high.
        let low_tag_result = dummy_result(
            MIN_SHARED_TAGS_FOR_PROFILE - 1,
            MIN_TAGS_FOR_GENOME,
            PROFILE_MIN_ANI + 1.0,
        );
        assert!(!filter_results_for_profile(
            &low_tag_result,
            None,
            MIN_SHARED_TAGS_FOR_PROFILE,
            MIN_TAGS_FOR_GENOME
        ));

        // Lowering the threshold should admit the same low-tag result.
        assert!(filter_results_for_profile(
            &low_tag_result,
            None,
            1,
            MIN_TAGS_FOR_GENOME
        ));

        // A small genome (few reference tags) is filtered at the default threshold but
        // admitted when min_tags_genome is lowered.
        let small_genome_result = dummy_result(
            MIN_SHARED_TAGS_FOR_PROFILE,
            MIN_TAGS_FOR_GENOME - 1,
            PROFILE_MIN_ANI + 1.0,
        );
        assert!(!filter_results_for_profile(
            &small_genome_result,
            None,
            MIN_SHARED_TAGS_FOR_PROFILE,
            MIN_TAGS_FOR_GENOME
        ));
        assert!(filter_results_for_profile(
            &small_genome_result,
            None,
            MIN_SHARED_TAGS_FOR_PROFILE,
            20
        ));

        // A result with zero shared tags should always be filtered out.
        let zero_result = dummy_result(0, MIN_TAGS_FOR_GENOME, PROFILE_MIN_ANI + 1.0);
        assert!(!filter_results_for_profile(
            &zero_result,
            None,
            1,
            MIN_TAGS_FOR_GENOME
        ));
    }

    #[test]
    fn test_lookup_tag_coverage_exact_and_mismatch() {
        let mut sample_counts: FxHashMap<Hash, u32> = FxHashMap::default();
        let ref_seq = b"AAACCC";
        let exact_hash = hash_bytes(ref_seq);
        let neighbor_seq = b"AAACCG"; // 1 mismatch
        let neighbor_hash = hash_bytes(neighbor_seq);
        let neighbors = one_mismatch_canonical_hashes(ref_seq);

        sample_counts.insert(exact_hash, 5);
        sample_counts.insert(neighbor_hash, 3);

        // exact mode：只命中 exact
        assert_eq!(
            lookup_tag_coverage(exact_hash, None, &sample_counts, 0),
            Some(5)
        );
        // mismatch mode：优先 exact（5 > 3）
        assert_eq!(
            lookup_tag_coverage(exact_hash, Some(&neighbors), &sample_counts, 1),
            Some(5)
        );

        // 把 exact 计数设为 0，mismatch mode 应命中 neighbor
        sample_counts.insert(exact_hash, 0);
        assert_eq!(
            lookup_tag_coverage(exact_hash, Some(&neighbors), &sample_counts, 1),
            Some(3)
        );

        // 无预计算邻居时 mismatch mode 只能 exact match
        assert_eq!(
            lookup_tag_coverage(exact_hash, None, &sample_counts, 1),
            None
        );

        // 现算封装（无缓存路径）应与预生成邻居的查表结果一致
        assert_eq!(
            lookup_tag_coverage_regen(exact_hash, Some(&ref_seq.to_vec()), &sample_counts, 1),
            Some(3)
        );
        assert_eq!(
            lookup_tag_coverage_regen(exact_hash, None, &sample_counts, 1),
            None
        );
        assert_eq!(
            lookup_tag_coverage_regen(exact_hash, Some(&ref_seq.to_vec()), &sample_counts, 0),
            None
        );
    }

    #[test]
    fn test_calculate_statistics_mismatch_increases_shared() {
        // 构造 100 个长度 32 的参考 tag，其中 70 个在样本中被观察到。
        // 在 mismatch 模型下，同样的 observed fraction 对应更低的真实 ANI。
        let total_ref = 100usize;
        let covs = vec![1u32; 70];
        let tag_lengths = vec![32u8; total_ref];

        let exact_result =
            calculate_statistics(covs.clone(), &tag_lengths, 1000, total_ref, 0, 0.0);
        let mm_result = calculate_statistics(covs, &tag_lengths, 1000, total_ref, 1, 0.0);

        assert_eq!(exact_result.shared_tags, mm_result.shared_tags);
        assert!(
            exact_result.adjusted_ani > mm_result.adjusted_ani,
            "exact ANI {} should be > mismatch ANI {}",
            exact_result.adjusted_ani,
            mm_result.adjusted_ani
        );
    }

    #[test]
    fn test_error_aware_inversion_recovers_true_ani() {
        // 合成场景：真实 ANI a=0.97，per-base 错误率 e=0.005，tag 长 ℓ=32。
        // 观察模型：q = a(1-e)，C = P(≤1 mismatch | q)。error-aware 反推应恢复 a。
        let a_true = 0.97;
        let e = 0.005;
        let len = 32usize;
        let q = a_true * (1.0 - e);
        let c = crate::extract::p_detect_one_mismatch(q, len);

        let a_recovered = ani_from_containment_one_mismatch_err(c, len, e);
        assert!(
            (a_recovered - a_true).abs() < 0.002,
            "error-aware inversion recovered {}, expected ~{}",
            a_recovered,
            a_true
        );

        // 未校正（旧）反推应明显偏低（约 (1-e) 因子）。
        let a_uncorrected = ani_from_containment_one_mismatch(c, len);
        assert!(
            a_uncorrected < a_true - 0.003,
            "uncorrected inversion {} should be biased well below {}",
            a_uncorrected,
            a_true
        );
    }

    #[test]
    fn test_error_aware_inversion_e0_matches_old() {
        // e=0 时必须与旧公式逐位一致。
        for &len in &[30usize, 32, 34] {
            for &c in &[0.05, 0.3, 0.7, 0.95, 1.0] {
                let old = ani_from_containment_one_mismatch(c, len);
                let new = ani_from_containment_one_mismatch_err(c, len, 0.0);
                assert!(
                    (old - new).abs() < 1e-12,
                    "len={} c={}: {} vs {}",
                    len,
                    c,
                    old,
                    new
                );
            }
        }
    }

    #[test]
    fn test_pooled_error_rate_recovers_e() {
        // ℓ=32，q=0.995（e=0.005）：E[mm1-only]/E[exact] = ℓ(1-q)/q。
        let len = 32u8;
        let q = 0.995f64;
        let exact = 10_000u64;
        let mm1 = (len as f64 * (1.0 - q) / q * exact as f64).round() as u64;
        let mut classes: FxHashMap<u8, (u64, u64)> = FxHashMap::default();
        classes.insert(len, (exact, mm1));
        let e = pooled_error_rate(&classes).expect("should estimate");
        assert!((e - 0.005).abs() < 0.0005, "estimated e={}", e);

        // tag 太少 → None（调用方回退 e=0）。
        let mut sparse: FxHashMap<u8, (u64, u64)> = FxHashMap::default();
        sparse.insert(len, (10, 1));
        assert!(pooled_error_rate(&sparse).is_none());
    }

    #[test]
    fn test_sample_error_rate_override_paths() {
        // --no-error-correction 恒为 0（即使有 override）；--read-error-rate 优先；
        // 无 override 且 mm1 时走数据估计。这里用空 DB/样本触发估计回退（e=0）。
        let empty_db: Vec<SyldbEntry> = Vec::new();
        let empty_counts: FxHashMap<Hash, u32> = FxHashMap::default();

        assert_eq!(
            sample_error_rate(&empty_db, &empty_counts, 1, Some(0.01), true, None),
            0.0
        );
        assert_eq!(
            sample_error_rate(&empty_db, &empty_counts, 1, Some(0.01), false, None),
            0.01
        );
        // mismatch=0 时完全忽略 error correction 设置。
        assert_eq!(
            sample_error_rate(&empty_db, &empty_counts, 0, Some(0.01), false, None),
            0.0
        );
        // 无 override + 无数据 → 估计回退到 0（旧行为）。
        assert_eq!(
            sample_error_rate(&empty_db, &empty_counts, 1, None, false, None),
            0.0
        );
    }

    #[test]
    fn test_estimate_read_error_rate_synthetic() {
        // 构造一个"近同一"基因组：1000 个长度 32 的参考 tag。
        // 样本中 exact 命中 900 个，另有 144 个以 1-mismatch 邻居形式命中
        // （比例 ≈ ℓ(1-q)/q = 32·0.005/0.995 ≈ 0.1608 → e 应估计为 ~0.005）。
        let n_tags = 1000usize;
        let n_exact = 900usize;
        let n_mm1 = 144usize;
        let mut tags = Vec::with_capacity(n_tags);
        let mut tag_seqs = Vec::with_capacity(n_tags);
        let mut sample_counts: FxHashMap<Hash, u32> = FxHashMap::default();

        // 与 extract 侧一致的 canonical 形式（正向与反向互补取字典序较小者）。
        let revcomp = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'T' => b'A',
                    b'C' => b'G',
                    _ => b'C',
                })
                .collect()
        };
        let canon = |s: &[u8]| -> Vec<u8> {
            let rc = revcomp(s);
            if s <= rc.as_slice() {
                s.to_vec()
            } else {
                rc
            }
        };

        // 用确定性伪随机序列作为 tag（互不相同的合法 ACGT 序列即可）。
        let mut rng: u64 = 0x9e3779b97f4a7c15;
        let mut mk_seq = move || -> Vec<u8> {
            (0..32)
                .map(|_| {
                    rng = rng
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    b"ACGT"[(rng >> 33) as usize & 3]
                })
                .collect()
        };

        for _ in 0..n_exact {
            let seq = canon(&mk_seq());
            tags.push(hash_bytes(&seq));
            sample_counts.insert(hash_bytes(&seq), 1);
            tag_seqs.push(seq);
        }
        // mm1-only：把序列的第 5 位换成不同碱基，样本里只存突变体的 canonical hash。
        for _ in 0..n_mm1 {
            let seq = canon(&mk_seq());
            let mut mutated = seq.clone();
            mutated[5] = match mutated[5] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
            let m_hash = hash_bytes(&canon(&mutated));
            // one_mismatch_canonical_hashes 应覆盖该突变体；防御性检查，不满足就跳过。
            if one_mismatch_canonical_hashes(&seq).contains(&m_hash) {
                tags.push(hash_bytes(&seq));
                sample_counts.insert(m_hash, 1);
                tag_seqs.push(seq);
            }
        }
        // 其余 tag 不在样本中。
        while tags.len() < n_tags {
            let seq = canon(&mk_seq());
            tags.push(hash_bytes(&seq));
            tag_seqs.push(seq);
        }

        let entry = SyldbEntry {
            sequence_id: "g1".to_string(),
            tags,
            tag_lengths: vec![32u8; n_tags],
            genome_source: "g1".to_string(),
            tag_uniqueness: None,
            tag_seqs: Some(tag_seqs),
            enzyme: "BcgI".to_string(),
            tag_positions: None,
            seq_len: 0,
        };
        let db = vec![entry];
        let e = estimate_read_error_rate(&db, &sample_counts, None);
        assert!((e - 0.005).abs() < 0.002, "estimated e={}", e);

        // 预计算邻居缓存路径应与现算路径给出完全相同的估计
        let cache = MismatchNeighborCache::build(&db);
        let e_cached = estimate_read_error_rate(&db, &sample_counts, Some(&cache));
        assert_eq!(e, e_cached, "cached vs regen neighbor path must agree");
    }

    #[test]
    fn test_enzyme_compat_guard() {
        // 匹配（含顺序/空白差异）→ 通过。
        assert!(check_enzyme_compat(Some("BcgI"), Some("BcgI"), false, "t").is_ok());
        assert!(
            check_enzyme_compat(Some("BcgI,BslFI"), Some(" BslFI , BcgI "), false, "t").is_ok()
        );

        // DB 有样本缺失的酶 → 硬错误；--allow-enzyme-mismatch → 通过。
        assert!(
            check_enzyme_compat(Some("BcgI,BslFI,CspCI,AloI"), Some("BcgI"), false, "t").is_err()
        );
        assert!(
            check_enzyme_compat(Some("BcgI,BslFI,CspCI,AloI"), Some("BcgI"), true, "t").is_ok()
        );

        // 样本多出 DB 没有的酶 → 仅警告，不硬错。
        assert!(check_enzyme_compat(Some("BcgI"), Some("BcgI,AloI"), false, "t").is_ok());

        // 任一侧缺酶信息（旧格式文件）→ 跳过检查。
        assert!(check_enzyme_compat(None, Some("BcgI"), false, "t").is_ok());
        assert!(check_enzyme_compat(Some("BcgI"), None, false, "t").is_ok());
        assert!(check_enzyme_compat(Some(""), Some("BcgI"), false, "t").is_ok());
    }

    /// 构造过度剥离场景（v2 阈值）：
    /// - A = 赢家，与 B 共享 tag 1..=100、与 C/D 共享 1..=60，ANI 最高 → 赢得全部共享 tag。
    /// - B = 近全灭输家：100 个共享 tag 全丢，仅剩 4 个独有 tag（存活 4% ≤ 5%）→ 应被保护。
    /// - C = 普通菌株簇输家：丢 60/100（存活 40% > 5%）→ 不应被保护（v1 的 >50% 丢失
    ///   阈值会误保护它）。
    /// - D = 弱初始证据：60 个共享 tag 全丢（存活 0%），但初始共享 60 < 100 → 不应被保护。
    fn over_stripped_fixture() -> (Vec<SyldbEntry>, Vec<SylspEntry>, Vec<QueryResult>) {
        let shared_ab: Vec<Hash> = (1u64..=100).collect();
        let b_unique: Vec<Hash> = (2001u64..=2004).collect();
        let c_unique: Vec<Hash> = (3001u64..=3040).collect();
        let a_unique: Hash = 9001; // 不在样本中
        let d_unique: Hash = 9501; // 不在样本中

        let mk_db = |id: &str, shared: &[Hash], unique: &[Hash]| {
            let mut tags: Vec<Hash> = shared.to_vec();
            tags.extend_from_slice(unique);
            SyldbEntry {
                sequence_id: id.to_string(),
                tag_lengths: vec![32u8; tags.len()],
                tags,
                genome_source: format!("{}.fasta", id),
                tag_uniqueness: None,
                tag_seqs: None,
                enzyme: "BcgI".to_string(),
                tag_positions: None,
                seq_len: 0,
            }
        };
        let db = vec![
            mk_db("A", &shared_ab, &[a_unique]),
            mk_db("B", &shared_ab, &b_unique),
            mk_db("C", &shared_ab[..60], &c_unique),
            mk_db("D", &shared_ab[..60], &[d_unique]),
        ];

        // 样本：共享 tag 覆盖度 4，B 独有 tag 覆盖度 5，C 独有 tag 覆盖度 3。
        let mut sample = Vec::new();
        let mut push_tags = |tags: &[Hash], copies: usize, prefix: &str| {
            for &t in tags {
                for i in 0..copies {
                    sample.push(SylspEntry {
                        sequence_id: format!("{}{}_{}", prefix, t, i),
                        tag: t,
                        tag_length: 32,
                        sample_source: "s1".to_string(),
                        enzyme: "BcgI".to_string(),
                    });
                }
            }
        };
        push_tags(&shared_ab, 4, "rs");
        push_tags(&b_unique, 5, "rb");
        push_tags(&c_unique, 3, "rc");

        // 初始（重分配前）结果：均通过 profile 过滤，A 的 ANI 最高 → 赢得所有共享 tag。
        let mk_init = |id: &str, shared: usize, ref_tags: usize, ani: f64| {
            let mut r = dummy_result(shared, ref_tags, ani);
            r.contig_name = id.to_string();
            r.sample_file = "s1".to_string();
            r
        };
        let initial = vec![
            mk_init("A", 100, 101, 99.9),
            mk_init("B", 100, 104, 99.0),
            mk_init("C", 100, 100, 98.5),
            mk_init("D", 60, 61, 98.0),
        ];

        (db, sample, initial)
    }

    #[test]
    fn test_reassign_over_stripping_protection() {
        let (db, sample, initial) = over_stripped_fixture();
        let (winner_map, interner) = build_winner_table(&initial, &db, false);

        let min_ani = 95.0;
        let min_shared = 50;
        let min_tags_genome = 1;
        // mm0 → error rate 恒为 0；与 profile 编排层下传的 per-source 表结构一致
        let error_rates: FxHashMap<String, f64> = [("s1".to_string(), 0.0)].into_iter().collect();

        // 保护开启：B（存活 4%）被保留 —— 初始 ANI/shared_tags，重分配后的 eff_cov。
        let protected = recalculate_with_winner_table(
            &db,
            &sample,
            &winner_map,
            &interner,
            min_ani,
            false,
            0,
            min_shared,
            min_tags_genome,
            &error_rates,
            None,
            &initial,
            true,
        );
        let b = protected
            .iter()
            .find(|r| r.genome_file == "B.fasta")
            .expect("near-annihilated genome B (4% survival) should be protected");
        assert_eq!(
            b.adjusted_ani, 99.0,
            "protected genome keeps pre-reassignment ANI"
        );
        assert_eq!(
            b.shared_tags, 100,
            "protected genome keeps pre-reassignment shared tags"
        );
        assert_eq!(
            b.eff_cov, 5.0,
            "protected genome uses post-reassignment coverage for abundance"
        );
        assert!(
            protected.iter().any(|r| r.genome_file == "A.fasta"),
            "winner A still reported"
        );
        assert!(
            !protected.iter().any(|r| r.genome_file == "C.fasta"),
            "ordinary cluster loser C (60% loss, 40% survival) must NOT be protected"
        );
        assert!(
            !protected.iter().any(|r| r.genome_file == "D.fasta"),
            "genome D with weak initial evidence (60 < 100 initial shared) must NOT be protected"
        );

        // 保护关闭（--no-reassign-protection）：B/C/D 均被剥离后过滤掉，与旧行为一致。
        let unprotected = recalculate_with_winner_table(
            &db,
            &sample,
            &winner_map,
            &interner,
            min_ani,
            false,
            0,
            min_shared,
            min_tags_genome,
            &error_rates,
            None,
            &initial,
            false,
        );
        assert!(
            !unprotected.iter().any(|r| r.genome_file == "B.fasta"),
            "without protection B is stripped below the floor and dropped"
        );
        assert!(!unprotected.iter().any(|r| r.genome_file == "C.fasta"));
        assert!(!unprotected.iter().any(|r| r.genome_file == "D.fasta"));
        assert!(unprotected.iter().any(|r| r.genome_file == "A.fasta"));

        // 防膨胀护栏：初始 ANI 低于 min_ani 的基因组即使被近全灭也不受保护。
        let mut low_ani_initial = initial.clone();
        // B 初始 ANI 不达标；重建 winner table（B 的 ANI 变了，但 A 仍赢所有共享 tag）。
        low_ani_initial[1].adjusted_ani = 90.0;
        let (winner_map2, interner2) = build_winner_table(&low_ani_initial, &db, false);
        let guarded = recalculate_with_winner_table(
            &db,
            &sample,
            &winner_map2,
            &interner2,
            min_ani,
            false,
            0,
            min_shared,
            min_tags_genome,
            &error_rates,
            None,
            &low_ani_initial,
            true,
        );
        assert!(
            !guarded.iter().any(|r| r.genome_file == "B.fasta"),
            "genome failing min-ani on pre-reassignment stats must not be protected"
        );
    }

    // ---- anchor 置信度（breadth/uniformity） ----

    /// 构造带位置索引的单 entry；tags 用互异哈希避免聚合去重。
    fn pos_entry(
        source: &str,
        seq_id: &str,
        tags: Vec<Hash>,
        pos: Vec<u32>,
        len: u32,
    ) -> SyldbEntry {
        SyldbEntry {
            sequence_id: seq_id.to_string(),
            tag_lengths: vec![32u8; tags.len()],
            tags,
            genome_source: source.to_string(),
            tag_uniqueness: None,
            tag_seqs: None,
            enzyme: "BcgI".to_string(),
            tag_positions: Some(pos),
            seq_len: len,
        }
    }

    #[test]
    fn test_aggregate_positions_cumulative_offsets() {
        // 同一基因组的两条 contig：第二条的位置应整体偏移第一条的长度（TGT 式基因组坐标）
        let c1 = pos_entry("/db/g1.fasta", "c1", vec![1, 2], vec![10, 500], 1000);
        let c2 = pos_entry("/db/g1.fasta", "c2", vec![3], vec![20], 500);
        let out = aggregate_db_by_genome(vec![c1, c2]);
        assert_eq!(out.len(), 1);
        let g = &out[0];
        assert_eq!(g.seq_len, 1500, "基因组长度为 contig 长度之和");
        let pos = g.tag_positions.as_ref().unwrap();
        // 聚合后按 (hash,...) 排序，位置随 tag 走：tag 3 的位置应为 1000+20
        let get = |t: Hash| {
            let i = g.tags.iter().position(|&x| x == t).unwrap();
            pos[i]
        };
        assert_eq!(get(1), 10);
        assert_eq!(get(2), 500);
        assert_eq!(get(3), 1020, "第二条 contig 的 tag 位置应偏移 1000");
    }

    #[test]
    fn test_aggregate_positions_invalidated_by_v1_contig() {
        // 任一 contig 缺位置（v1 旧库），整个基因组位置索引作废
        let c1 = pos_entry("/db/g1.fasta", "c1", vec![1], vec![10], 1000);
        let mut c2 = pos_entry("/db/g1.fasta", "c2", vec![2], vec![20], 500);
        c2.tag_positions = None;
        c2.seq_len = 0;
        let out = aggregate_db_by_genome(vec![c1, c2]);
        assert!(out[0].tag_positions.is_none());
    }

    #[test]
    fn test_anchor_confidence_spread_vs_clustered() {
        // 基因组：10 个锚点均匀分布在 10 kb 上
        let tags: Vec<Hash> = (1u64..=10).collect();
        let pos: Vec<u32> = (0..10).map(|i| i * 1000).collect();
        let entry = pos_entry("g1.fasta", "g1", tags.clone(), pos, 10_000);

        // 全命中（均匀散布）→ breadth 接近 1，最大间隙 ~10%
        let all: FxHashMap<Hash, u32> = tags.iter().map(|&t| (t, 1)).collect();
        let a = anchor_confidence(&entry, 0, &all, 0, None).unwrap();
        assert_eq!(a.covered, 10);
        assert!(a.breadth > 0.9, "spread breadth={}", a.breadth);
        assert!(a.max_gap_frac < 0.15, "spread max_gap={}", a.max_gap_frac);
        assert!(a.gap_cv.unwrap() < 0.2, "spread 等距锚点 CV 应接近 0");

        // 只命中前 3 个（扎堆在 20% 区域）→ breadth 低、最大间隙大
        let clustered: FxHashMap<Hash, u32> = tags[..3].iter().map(|&t| (t, 1)).collect();
        let c = anchor_confidence(&entry, 0, &clustered, 0, None).unwrap();
        assert_eq!(c.covered, 3);
        assert!(c.breadth < 0.25, "clustered breadth={}", c.breadth);
        assert!(c.max_gap_frac > 0.6, "clustered max_gap={}", c.max_gap_frac);

        // 无位置索引（旧库）→ None
        let mut legacy = entry.clone();
        legacy.tag_positions = None;
        assert!(anchor_confidence(&legacy, 0, &all, 0, None).is_none());

        // 样本无命中 → None
        let empty: FxHashMap<Hash, u32> = FxHashMap::default();
        assert!(anchor_confidence(&entry, 0, &empty, 0, None).is_none());
    }
}
