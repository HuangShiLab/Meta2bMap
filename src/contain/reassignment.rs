use super::*;

/// 计算一个（基因组, 样本）对的 anchor 置信度。命中判定与 containment 完全同语义
/// （exact 或经 `MismatchNeighborCache`/tag_seqs 的 1-mismatch 邻居查询）。
/// 数据库无位置索引（v1 旧库、sketch 模式）时返回 None。
pub(super) fn anchor_confidence(
    entry: &SyldbEntry,
    entry_idx: usize,
    sample_counts: &FxHashMap<Hash, u32>,
    mismatch: usize,
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> Option<AnchorConfidence> {
    let positions = entry.tag_positions.as_ref()?;
    if entry.seq_len == 0 || positions.len() != entry.tags.len() || entry.tags.is_empty() {
        return None;
    }
    let mean_tag_len = if entry.tag_lengths.is_empty() {
        0.0
    } else {
        entry.tag_lengths.iter().map(|&l| l as f64).sum::<f64>() / entry.tag_lengths.len() as f64
    };
    let mut covered: Vec<u32> = Vec::new();
    for (i, &tag_hash) in entry.tags.iter().enumerate() {
        let hit = match neighbor_cache {
            Some(cache) => {
                lookup_tag_coverage(tag_hash, cache.get(entry_idx, i), sample_counts, mismatch)
                    .is_some()
            }
            None => lookup_tag_coverage_regen(
                tag_hash,
                entry.tag_seqs.as_ref().and_then(|s| s.get(i)),
                sample_counts,
                mismatch,
            )
            .is_some(),
        };
        if hit {
            covered.push(positions[i]);
        }
    }
    if covered.is_empty() {
        return None;
    }
    covered.sort_unstable();
    let m = covered.len();
    let genome_len = entry.seq_len as f64;
    let span = (covered[m - 1] - covered[0]) as f64 + mean_tag_len;
    let breadth = (span / genome_len).clamp(0.0, 1.0);
    // 未覆盖区域 = 相邻命中锚点间距 + 两端的边缘空档（5'端 0→首个命中、3'端 末个命中→L）。
    // 边缘空档必须计入：命中扎堆在局部时，最大的未覆盖区域往往在两端。
    let mut regions: Vec<f64> = Vec::with_capacity(m + 1);
    regions.push(covered[0] as f64);
    regions.extend(covered.windows(2).map(|w| (w[1] - w[0]) as f64));
    regions.push((genome_len - covered[m - 1] as f64 - mean_tag_len).max(0.0));
    let max_gap = regions.iter().cloned().fold(0.0f64, f64::max);
    let max_gap_frac = (max_gap / genome_len).clamp(0.0, 1.0);
    if m < 2 {
        return Some(AnchorConfidence {
            covered: m,
            breadth,
            gap_cv: None,
            max_gap_frac,
        });
    }
    // CV 只用相邻命中锚点间距（边缘空档长度依赖 contig 边界，不属于锚点分布本身）
    let gaps = &regions[1..regions.len() - 1];
    let gap_cv = if m >= 3 {
        let mean = gaps.iter().sum::<f64>() / gaps.len() as f64;
        if mean > 0.0 {
            let var = gaps.iter().map(|g| (g - mean).powi(2)).sum::<f64>() / gaps.len() as f64;
            Some(var.sqrt() / mean)
        } else {
            None
        }
    } else {
        None
    };
    Some(AnchorConfidence {
        covered: m,
        breadth,
        gap_cv,
        max_gap_frac,
    })
}

// 新增：k-mer重新分配相关的结构体和函数

// Winner table条目结构 - 对应sylph中的 (f64, &'a GenomeSketch, bool)
// genome 用 u32 索引（通过 GenomeInterner 驻留），而不是每个 tag 都存一份 String，
// winner map 可能有上千万条目，String→u32 大幅降低内存并把比较变成整数比较。
#[derive(Debug, Clone)]
pub(super) struct WinnerTableEntry {
    pub ani: f64,
    pub genome_idx: u32,
    pub was_reassigned: bool,
}

/// 把 genome_id 字符串驻留成 u32 索引，供 winner table 复用。
pub(super) struct GenomeInterner {
    ids: Vec<String>,
    idx: FxHashMap<String, u32>,
}

impl GenomeInterner {
    fn new() -> Self {
        Self {
            ids: Vec::new(),
            idx: FxHashMap::default(),
        }
    }
    fn intern(&mut self, id: &str) -> u32 {
        if let Some(&i) = self.idx.get(id) {
            return i;
        }
        let i = self.ids.len() as u32;
        self.ids.push(id.to_string());
        self.idx.insert(id.to_string(), i);
        i
    }
    fn get(&self, id: &str) -> Option<u32> {
        self.idx.get(id).copied()
    }
    fn resolve(&self, i: u32) -> &str {
        &self.ids[i as usize]
    }
}

// 构建winner table - 借鉴sylph的高效实现
pub(super) fn build_winner_table<'a>(
    results: &'a [QueryResult],
    db_entries: &'a [SyldbEntry],
    log_reassign: bool,
) -> (FxHashMap<Hash, WinnerTableEntry>, GenomeInterner) {
    eprintln!(
        "Building winner table for {} results and {} database entries",
        results.len(),
        db_entries.len()
    );

    let mut tag_to_genome_map: FxHashMap<Hash, WinnerTableEntry> = FxHashMap::default();
    let mut interner = GenomeInterner::new();

    // 关键优化1：构建sequence_id到db_entry的直接映射，避免O(G)查找
    let mut seq_id_to_entry: FxHashMap<String, &SyldbEntry> = FxHashMap::default();
    for entry in db_entries {
        seq_id_to_entry.insert(entry.sequence_id.clone(), entry);
    }

    eprintln!(
        "Built seq_id_to_entry mapping with {} entries",
        seq_id_to_entry.len()
    );

    // 关键优化2：借鉴sylph的直接遍历方式，避免复杂的嵌套查找
    for res in results.iter() {
        // O(1)查找，而不是O(G)的find操作
        if let Some(db_entry) = seq_id_to_entry.get(&res.contig_name) {
            // 每个基因组只驻留一次，tag 循环里只用 u32，避免逐 tag 的 String 分配
            let genome_idx = interner.intern(extract_genome_id_from_path(&db_entry.genome_source));

            // 借鉴sylph的简洁遍历方式
            for tag in &db_entry.tags {
                let entry = tag_to_genome_map
                    .entry(*tag)
                    .or_insert_with(|| WinnerTableEntry {
                        ani: res.adjusted_ani,
                        genome_idx,
                        was_reassigned: false,
                    });

                // 关键：选择ANI最高的基因组作为该tag的"赢家"
                if res.adjusted_ani > entry.ani {
                    *entry = WinnerTableEntry {
                        ani: res.adjusted_ani,
                        genome_idx,
                        was_reassigned: true,
                    };
                }
            }
        } else {
            eprintln!(
                "Warning: No database entry found for contig {}",
                res.contig_name
            );
        }
    }

    eprintln!(
        "Winner table built with {} unique tags",
        tag_to_genome_map.len()
    );

    // 记录重新分配日志（借鉴sylph的简洁实现）
    if log_reassign {
        eprintln!("------------- Logging tag reassignments -----------------");
        let mut genome_to_index: FxHashMap<String, usize> = FxHashMap::default();
        for (i, res) in results.iter().enumerate() {
            eprintln!("Index\t{}\t{}\t{}", i, res.genome_file, res.contig_name);
            genome_to_index.insert(res.genome_file.clone(), i);
        }

        // 关键优化3：借鉴sylph的简洁并行计算，避免复杂的映射查找
        (0..results.len()).into_par_iter().for_each(|i| {
            let res = &results[i];
            let mut reassign_edge_map: FxHashMap<(usize, usize), usize> = FxHashMap::default();

            // 使用优化后的seq_id_to_entry映射
            if let Some(db_entry) = seq_id_to_entry.get(&res.contig_name) {
                for tag in &db_entry.tags {
                    if let Some(winner_entry) = tag_to_genome_map.get(tag) {
                        let winner_genome = interner.resolve(winner_entry.genome_idx);
                        if winner_genome != res.genome_file {
                            if let Some(&winner_index) = genome_to_index.get(winner_genome) {
                                let edge_count =
                                    reassign_edge_map.entry((winner_index, i)).or_insert(0);
                                *edge_count += 1;
                            }
                        }
                    }
                }
            }

            // 直接输出，避免收集到向量中
            for ((from_idx, to_idx), count) in reassign_edge_map {
                if count > 10 {
                    eprintln!("{}->{}\t{}\ttags reassigned", from_idx, to_idx, count);
                }
            }
        });
    }

    // 添加调试信息：统计重新分配的情况
    let mut reassigned_tags = 0;
    let mut total_tags = 0;
    for entry in tag_to_genome_map.values() {
        total_tags += 1;
        if entry.was_reassigned {
            reassigned_tags += 1;
        }
    }
    eprintln!(
        "Reassignment statistics: {}/{} tags were reassigned ({:.2}%)",
        reassigned_tags,
        total_tags,
        if total_tags > 0 {
            reassigned_tags as f64 / total_tags as f64 * 100.0
        } else {
            0.0
        }
    );

    // tag 重叠分析纯属诊断信息，却要对所有基因组的所有 tag 再建一次 FxHashMap，
    // 代价高。仅在 debug 日志开启时执行。
    if log::log_enabled!(log::Level::Debug) {
        let mut tag_counts: FxHashMap<Hash, usize> = FxHashMap::default();
        for db_entry in db_entries {
            for tag in &db_entry.tags {
                *tag_counts.entry(*tag).or_insert(0) += 1;
            }
        }

        let overlapping_tags = tag_counts.values().filter(|&&count| count > 1).count();
        let total_unique_tags = tag_counts.len();
        eprintln!(
            "Tag overlap analysis: {}/{} unique tags are shared between genomes ({:.2}%)",
            overlapping_tags,
            total_unique_tags,
            if total_unique_tags > 0 {
                overlapping_tags as f64 / total_unique_tags as f64 * 100.0
            } else {
                0.0
            }
        );

        if overlapping_tags > 0 {
            eprintln!("Shared tags found! This should enable reassignment.");
        } else {
            eprintln!("No shared tags found. Reassignment cannot work without overlapping tags.");
        }
    }

    (tag_to_genome_map, interner)
}

// Per-sample winner-table recalculation — the core of recalculate_with_winner_table.
// Shared by the 2bRAD path (counts built from SylspEntry lists) and the sketch path
// (counts borrowed directly from SequencesSketch::kmer_counts).
#[allow(clippy::too_many_arguments)]
pub(super) fn recalculate_one_sample_with_winner_table(
    sample_source: &str,
    sample_counts: &FxHashMap<Hash, u32>,
    total_sample_tags: usize,
    db_entries: &[SyldbEntry],
    winner_map: &FxHashMap<Hash, WinnerTableEntry>,
    interner: &GenomeInterner,
    min_ani: f64,
    log_reassign: bool,
    mismatch: usize,
    min_shared_tags: usize,
    min_tags_genome: usize,
    error_rate: f64, // 与初始 pass 输入相同，由编排层算好一次下传
    neighbor_cache: Option<&MismatchNeighborCache>,
    initial_by_contig: &FxHashMap<&str, &QueryResult>,
    reassign_protection: bool,
) -> Vec<QueryResult> {
    // 为每个基因组（已聚合）计算重新分配后的结果。
    // 只处理初始 pass 已命中的基因组：重分配只会把 tag 从基因组中剔除
    // （winner_map 把共享 tag 判给赢家，基因组不会新增覆盖），统计量相对初始 pass
    // 单调不增；相同的 filter_results_for_profile 阈值下，初始未命中的基因组重分配后
    // 也不可能通过。reassign_protection 路径同样只查 initial_by_contig，不受影响。
    // par_iter 对切片是 indexed iterator，collect 保持与串行一致的 db_entries 顺序。
    db_entries
        .par_iter()
        .enumerate()
        .filter_map(|(entry_idx, db_entry)| {
            // 最小标签数过滤
            if db_entry.tags.len() < min_tags_genome {
                return None;
            }
            if !initial_by_contig.contains_key(db_entry.sequence_id.as_str()) {
                return None;
            }

            let genome_id = extract_genome_id_from_path(&db_entry.genome_source);
            // 当前基因组在 winner table 中的索引（若从未赢得任何 tag 则为 None）
            let my_idx = interner.get(genome_id);
            let mut covs: Vec<u32> = Vec::new();
            let mut tags_lost_count = 0;

            // 只统计被 winner table 判给当前基因组的 tag 的覆盖度
            for (i, tag) in db_entry.tags.iter().enumerate() {
                let c = match if let Some(cache) = neighbor_cache {
                    lookup_tag_coverage(*tag, cache.get(entry_idx, i), sample_counts, mismatch)
                } else {
                    // 无缓存路径（sketch 模式等）：保持原来的现算行为
                    let seq = db_entry.tag_seqs.as_ref().and_then(|v| v.get(i));
                    lookup_tag_coverage_regen(*tag, seq, sample_counts, mismatch)
                } {
                    Some(c) if c > 0 => c,
                    _ => continue,
                };
                // winner table 目前基于 exact tag hash 构建；mismatch 命中时若 exact hash 不在 winner_map 中，
                // 则保守地视为归属于当前基因组（不扣除），避免过度惩罚真实但带 1 mismatch 的 tag。
                match winner_map.get(tag) {
                    Some(winner_entry) if Some(winner_entry.genome_idx) != my_idx => {
                        tags_lost_count += 1; // 该 tag 被分配给了其他基因组
                    }
                    _ => {
                        covs.push(c); // 归当前基因组所有
                    }
                }
            }

            let total_ref_tags = db_entry.tags.len();

            if log_reassign && tags_lost_count > 0 {
                eprintln!(
                    "Genome {} in sample {}: owned_tags={}, lost_tags={}, total_ref_tags={}",
                    genome_id,
                    sample_source,
                    covs.len(),
                    tags_lost_count,
                    total_ref_tags
                );
            }

            // 覆盖度校正后的统计
            let mut result = calculate_statistics(
                covs,
                &db_entry.tag_lengths,
                total_sample_tags,
                total_ref_tags,
                mismatch,
                error_rate,
            );
            result.sample_file = sample_source.to_string();
            result.genome_file = genome_id.to_string();
            result.contig_name = db_entry.sequence_id.clone();

            // 应用profile专用的过滤条件
            if filter_results_for_profile(&result, Some(min_ani), min_shared_tags, min_tags_genome) {
                return Some(result);
            }
            if !reassign_protection {
                return None;
            }
            // 过度剥离保护：winner-take-all 在密集多酶库上会把近缘菌株的整个 tag 集判给
            // 赢家，导致输家 post-reassignment ANI/shared_tags 崩塌并被 min-ani 过滤掉
            // （此时 filter_over_reassigned_genomes 根本来不及触发）。触发条件（v2，
            // 两个条件同时满足）：
            //   (a) 近全灭：重分配后存活的命中 tag ≤ REASSIGN_PROTECT_SURVIVAL_FRAC ×
            //       初始共享 tag 数（真阳性湮灭的特征是 2312/2312 全丢；普通菌株簇
            //       输家只丢一部分，不应被保护 —— v1 的 >50% 丢失阈值在此非特异）；
            //   (b) 强初始证据：初始共享 tag 数 ≥ max(REASSIGN_PROTECT_MIN_INITIAL_TAGS,
            //       min_shared_tags)。
            // 满足则以**重分配前**的 ANI/containment/tag 数保留该基因组。
            //
            // 设计取舍：
            // - ANI/tag 数取初始值（检测证据不该被重分配摧毁），但 eff_cov 取
            //   **重分配后**的值 —— 丰度只计入该基因组实际赢得的 tag，避免与赢家
            //   双重计数（重分配只能调丰度，不能杀死检测）。
            // - 防膨胀护栏：保留的基因组必须用其初始统计重新通过 profile 过滤
            //   （min-ani 作用于初始 ANI，min_shared_tags 作用于初始共享数）；
            //   初始 pass 本来已过滤过，这里显式复查以确保不变量。
            if let Some(init) = initial_by_contig.get(db_entry.sequence_id.as_str()) {
                let initial_shared = init.shared_tags;
                let survival_frac = result.shared_tags as f64 / initial_shared.max(1) as f64;
                let min_initial = min_shared_tags.max(REASSIGN_PROTECT_MIN_INITIAL_TAGS);
                if survival_frac <= REASSIGN_PROTECT_SURVIVAL_FRAC
                    && initial_shared >= min_initial
                    && filter_results_for_profile(
                        init,
                        Some(min_ani),
                        min_shared_tags,
                        min_tags_genome,
                    )
                {
                    let mut protected = (*init).clone();
                    protected.sample_file = sample_source.to_string();
                    protected.genome_file = genome_id.to_string();
                    protected.contig_name = db_entry.sequence_id.clone();
                    // 丰度相关字段用重分配后的值（只计实际赢得的 tag）
                    protected.eff_cov = result.eff_cov;
                    protected.eff_lambda = result.eff_lambda;
                    eprintln!(
                        "Reassignment protection: genome {} in sample {} kept only {}/{} initial shared tags ({:.1}% survival) and was stripped below the reporting floor; keeping pre-reassignment ANI {:.2} with post-reassignment eff_cov {:.4} (reassignment-contested)",
                        genome_id, sample_source, result.shared_tags, initial_shared,
                        survival_frac * 100.0, protected.adjusted_ani, protected.eff_cov
                    );
                    return Some(protected);
                }
            }
            None
        })
        .collect()
}

// 使用winner table重新计算统计结果 - 模仿sylph的get_stats函数
//
// `initial_results`：重分配前（初始 pass）的结果，用于过度剥离保护
// （reassign_protection = true 时）。初始结果按 contig_name（= 聚合后的基因组 id）索引。
#[allow(clippy::too_many_arguments)]
pub(super) fn recalculate_with_winner_table(
    db_entries: &[SyldbEntry],
    sample_entries: &[SylspEntry],
    winner_map: &FxHashMap<Hash, WinnerTableEntry>,
    interner: &GenomeInterner,
    min_ani: f64,
    log_reassign: bool,
    mismatch: usize,
    min_shared_tags: usize,
    min_tags_genome: usize,
    error_rates: &FxHashMap<String, f64>, // 每个样本源一次，由编排层算好下传
    neighbor_cache: Option<&MismatchNeighborCache>,
    initial_results: &[QueryResult],
    reassign_protection: bool,
) -> Vec<QueryResult> {
    eprintln!(
        "Recalculating with winner table for {} database entries and {} sample entries",
        db_entries.len(),
        sample_entries.len()
    );

    // 初始结果索引：contig_name（聚合后 = 基因组 id）-> 初始结果。
    // 注意不能用 genome_file 做 key：初始 pass 里 genome_file 被设为 db 路径（所有结果相同）。
    let initial_by_contig: FxHashMap<&str, &QueryResult> = initial_results
        .iter()
        .map(|r| (r.contig_name.as_str(), r))
        .collect();

    // 按样本源分组样本条目
    let mut sample_groups: FxHashMap<String, Vec<&SylspEntry>> = FxHashMap::default();
    for entry in sample_entries {
        sample_groups
            .entry(entry.sample_source.clone())
            .or_default()
            .push(entry);
    }

    let mut all_results = Vec::new();

    // 为每个样本源分别计算
    for (sample_source, group_entries) in sample_groups {
        let sample_counts = sample_tag_counts_ref(&group_entries);
        let total_sample_tags = group_entries.len();
        let error_rate = error_rates.get(&sample_source).copied().unwrap_or(0.0);
        let mut results = recalculate_one_sample_with_winner_table(
            &sample_source,
            &sample_counts,
            total_sample_tags,
            db_entries,
            winner_map,
            interner,
            min_ani,
            log_reassign,
            mismatch,
            min_shared_tags,
            min_tags_genome,
            error_rate,
            neighbor_cache,
            &initial_by_contig,
            reassign_protection,
        );
        all_results.append(&mut results);
    }

    eprintln!(
        "Recalculation completed: {} results after filtering",
        all_results.len()
    );
    all_results
}

// 过滤过度重新分配的基因组 - 完全模仿sylph的derep_if_reassign_threshold函数
pub(super) fn filter_over_reassigned_genomes(
    results_old: &[QueryResult],
    results_new: &[QueryResult],
    ani_thresh: f64,
    k: f64,
) -> Vec<QueryResult> {
    eprintln!(
        "Filtering over-reassigned genomes: old_results={}, new_results={}, ani_thresh={}, k={}",
        results_old.len(),
        results_new.len(),
        ani_thresh,
        k
    );

    let ani_thresh = ani_thresh / 100.0;

    // 构建genome_id到旧结果的映射
    let mut genome_to_old_result: FxHashMap<String, &QueryResult> = FxHashMap::default();
    for result in results_old.iter() {
        genome_to_old_result.insert(result.genome_file.clone(), result);
    }

    let threshold = f64::powf(ani_thresh, k);
    let mut return_vec = Vec::new();
    let mut filtered_count = 0;

    for result in results_new.iter() {
        if let Some(old_res) = genome_to_old_result.get(&result.genome_file) {
            let num_tag_reassign = (old_res.shared_tags - result.shared_tags) as f64;
            let reass_thresh = threshold * result.ref_tags as f64;

            if num_tag_reassign < reass_thresh {
                return_vec.push(result.clone());
            } else {
                eprintln!(
                    "genome {} had num tags reassigned = {}, threshold was {}, removing.",
                    result.genome_file, num_tag_reassign, reass_thresh
                );
                filtered_count += 1;
            }
        } else {
            // 如果没有找到旧结果，保留新结果
            return_vec.push(result.clone());
        }
    }

    eprintln!(
        "Filtering completed: {} genomes filtered out, {} genomes retained",
        filtered_count,
        return_vec.len()
    );

    return_vec
}

// 计算 G-score 的函数
// 输入：某个物种的 reads 数 S（所有 2bRAD markers 的总 reads）和测得的 tag 数目 t
// 输出：G-score = sqrt(S * t)
pub(super) fn calculate_gscore(reads_count: usize, tag_count: usize) -> f64 {
    ((reads_count as f64) * (tag_count as f64)).sqrt()
}

// 基于 G-score 过滤的函数
// 输入：物种列表（包含 S 和 t 信息）以及一个外部指定的阈值 gscore_threshold
// 输出：过滤后的物种列表，只保留 G-score >= gscore_threshold 的物种
pub(super) fn filter_species_by_gscore(
    species_results: &mut [SpeciesAbundanceResult],
    gscore_threshold: f64,
) -> Vec<SpeciesAbundanceResult> {
    eprintln!(
        "Filtering species by G-score threshold: {:.2}",
        gscore_threshold
    );

    let initial_count = species_results.len();

    // 首先计算每个物种的 G-score
    for species in species_results.iter_mut() {
        species.gscore = calculate_gscore(species.reads_count, species.total_tags);
    }

    // 过滤 G-score >= gscore_threshold 的物种
    let filtered_results: Vec<SpeciesAbundanceResult> = species_results
        .iter()
        .filter(|species| species.gscore >= gscore_threshold)
        .cloned()
        .collect();

    let filtered_count = filtered_results.len();
    let removed_count = initial_count - filtered_count;

    eprintln!(
        "G-score filtering results: {} species retained, {} species removed (threshold: {:.2})",
        filtered_count, removed_count, gscore_threshold
    );

    if removed_count > 0 {
        eprintln!("Removed species had G-scores below {:.2}", gscore_threshold);
    }

    filtered_results
}

// 重新计算丰度 - 模仿sylph的丰度计算逻辑
pub(super) fn recalculate_abundances_after_reassignment(
    results: &mut [QueryResult],
    _sample_entries: &[SylspEntry],
) {
    eprintln!("Recalculating abundances for {} results", results.len());

    // 计算总覆盖度
    let total_cov: f64 = results.iter().map(|r| r.eff_cov).sum();

    let total_seq_cov: f64 = results.iter().map(|r| r.eff_cov * r.ref_tags as f64).sum();

    eprintln!(
        "Total coverage: {:.6}, Total sequence coverage: {:.6}",
        total_cov, total_seq_cov
    );

    // 重新计算每个结果的丰度
    for result in results.iter_mut() {
        if total_cov > 0.0 {
            result.taxonomic_abundance = result.eff_cov / total_cov * 100.0;
        } else {
            result.taxonomic_abundance = 0.0;
        }

        if total_seq_cov > 0.0 {
            result.sequence_abundance =
                result.eff_cov * result.ref_tags as f64 / total_seq_cov * 100.0;
        } else {
            result.sequence_abundance = 0.0;
        }
    }

    eprintln!("Abundance recalculation completed");
}
