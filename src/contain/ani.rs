use super::*;

fn mean_u32(v: &[u32]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64
    }
}

/// sylph 的 ratio 估计器：从覆盖度直方图估计泊松均值 lambda。
pub(super) fn ratio_lambda(full_covs: &[u32], min_count_correct: f64) -> Option<f64> {
    let mut num_zero = 0usize;
    let mut count_map: FxHashMap<usize, usize> = FxHashMap::default();
    for &x in full_covs {
        if x == 0 {
            num_zero += 1;
        } else {
            *count_map.entry(x as usize).or_insert(0) += 1;
        }
    }
    if count_map.len() <= 1 {
        return None;
    }
    if full_covs.len() - num_zero < SAMPLE_SIZE_CUTOFF {
        return None;
    }
    let mut sort_vec: Vec<(usize, usize)> = count_map.iter().map(|(&k, &v)| (v, k)).collect();
    sort_vec.sort_by_key(|&(count, _)| std::cmp::Reverse(count));
    let most_ind = sort_vec[0].1;
    let count_p1 = *count_map.get(&(most_ind + 1))? as f64;
    let count = count_map[&most_ind] as f64;
    if count_p1 < min_count_correct || count < min_count_correct {
        return None;
    }
    Some(count_p1 / count * (most_ind + 1) as f64)
}

pub(super) fn empty_result(shared: usize, total_ref_tags: usize, query_tags: usize) -> QueryResult {
    QueryResult {
        sample_file: String::new(),
        genome_file: String::new(),
        contig_name: String::new(),
        adjusted_ani: 0.0,
        eff_cov: 0.0,
        ani_percentile: (0.0, 0.0),
        eff_lambda: 0.0,
        lambda_percentile: (0.0, 0.0),
        median_cov: 0.0,
        mean_cov_geq1: 0.0,
        containment_ind: format!("{}/{}", shared, total_ref_tags),
        naive_ani: 0.0,
        ref_tags: total_ref_tags,
        shared_tags: shared,
        query_tags,
        taxonomic_abundance: 0.0,
        sequence_abundance: 0.0,
    }
}

/// 多酶联合 ANI：按 tag 长度分区，信息加权最小二乘估计。
/// `classes` 映射 length -> (N_l, D_l)；`lambda` 为覆盖度校正参数，None 表示不做校正。
/// `e` 为 per-base read error rate（仅 mismatch=1 的 error-aware 反推使用；e=0 即旧行为）。
pub(super) fn joint_ani_from_classes(
    classes: &FxHashMap<u8, (usize, usize)>,
    lambda: Option<f64>,
    mismatch: usize,
    e: f64,
) -> Option<f64> {
    if mismatch == 0 {
        // exact matching：c_adj = a^ℓ，对 log 空间做加权最小二乘。
        let mut num = 0.0;
        let mut den = 0.0;
        for (&len, &(n_l, d_l)) in classes {
            if n_l == 0 || d_l == 0 {
                continue;
            }
            let c = d_l as f64 / n_l as f64;
            let c_adj = if let Some(lam) = lambda {
                let p = 1.0 - (-lam).exp();
                if p <= 0.0 {
                    continue;
                }
                (c / p).min(1.0)
            } else {
                c
            };
            let l = len as f64;
            num += n_l as f64 * l * c_adj.ln();
            den += n_l as f64 * l * l;
        }
        if den == 0.0 {
            return None;
        }
        Some((num / den).exp())
    } else {
        // ≤1 mismatch：先除以覆盖度校正因子得到 P_detect(q,ℓ)，再逐长度类反解 q 并除以
        // (1-e) 恢复真实 ANI a（error-aware；e=0 时与旧公式完全一致），最后加权平均。
        let mut weighted_a = 0.0;
        let mut total_weight = 0.0;
        for (&len, &(n_l, d_l)) in classes {
            if n_l == 0 || d_l == 0 {
                continue;
            }
            let c = d_l as f64 / n_l as f64;
            let c_adj = if let Some(lam) = lambda {
                let p = 1.0 - (-lam).exp();
                if p <= 0.0 {
                    continue;
                }
                (c / p).min(1.0)
            } else {
                c
            };
            let a_est = ani_from_containment_one_mismatch_err(c_adj, len as usize, e);
            let weight = n_l as f64 * len as f64;
            weighted_a += weight * a_est;
            total_weight += weight;
        }
        if total_weight == 0.0 {
            return None;
        }
        Some((weighted_a / total_weight).min(1.0))
    }
}

/// 计算单个基因组的朴素 + 覆盖度校正 ANI（sylph get_stats 风格）。
/// `covs` = 该基因组在样本中命中的 tag 的覆盖度（重数），长度 = 共享 tag 数；
/// `tag_lengths` = 该基因组每个参考 tag 的长度（与完整 tag 集一一对应）；
/// `query_tags` = 样本中总 tag 数；
/// `total_ref_tags` = 该基因组去重后的 tag 总数。
pub(super) fn calculate_statistics(
    mut covs: Vec<u32>,
    tag_lengths: &[u8],
    query_tags: usize,
    total_ref_tags: usize,
    mismatch: usize,
    error_rate: f64,
) -> QueryResult {
    let shared = covs.len();
    if shared == 0 || total_ref_tags == 0 || tag_lengths.len() != total_ref_tags {
        return empty_result(shared, total_ref_tags, query_tags);
    }

    let containment = shared as f64 / total_ref_tags as f64;

    covs.sort_unstable();
    let median_cov = covs[covs.len() / 2] as f64;
    let mean_geq1 = mean_u32(&covs);
    covs.resize(total_ref_tags, 0);

    // 完整覆盖向量：命中 tag 的覆盖度 + 漏掉的 tag 记为 0
    let full_covs = covs;

    // 按长度统计 (N_l, D_l)
    let mut length_classes: FxHashMap<u8, (usize, usize)> = FxHashMap::default();
    for (i, &len) in tag_lengths.iter().enumerate() {
        let entry = length_classes.entry(len).or_insert((0, 0));
        entry.0 += 1;
        if full_covs[i] > 0 {
            entry.1 += 1;
        }
    }

    // 朴素 ANI：不做覆盖度校正
    let naive_ani = joint_ani_from_classes(&length_classes, None, mismatch, error_rate)
        .unwrap_or_else(|| {
            if mismatch == 1 {
                // 单长度类时退到主导长度；无长度信息时用 K=32 近似。
                let dominant_len = length_classes
                    .iter()
                    .max_by_key(|(_, (n, _))| *n)
                    .map(|(&l, _)| l as usize)
                    .unwrap_or(K as usize);
                ani_from_containment_one_mismatch_err(containment, dominant_len, error_rate)
            } else {
                containment.powf(1.0 / K)
            }
        });

    // 是否需要覆盖度校正
    let (adjusted_ani, eff_cov) = if median_cov > MEDIAN_ANI_THRESHOLD {
        // 覆盖足够高，朴素 containment 已能反映一致性
        (naive_ani, median_cov)
    } else {
        match ratio_lambda(&full_covs, MIN_COUNT_CORRECT) {
            Some(lam) => (
                joint_ani_from_classes(&length_classes, Some(lam), mismatch, error_rate)
                    .unwrap_or(naive_ani),
                lam,
            ),
            None => (naive_ani, mean_geq1), // 点数不足，无法估计 lambda：回退到朴素 ANI
        }
    };
    let adjusted_ani = adjusted_ani.min(1.0); // 截断到 100%

    let mut result = empty_result(shared, total_ref_tags, query_tags);
    result.naive_ani = naive_ani * 100.0;
    result.adjusted_ani = adjusted_ani * 100.0;
    result.eff_cov = eff_cov;
    result.eff_lambda = eff_cov;
    result.median_cov = median_cov;
    result.mean_cov_geq1 = mean_geq1;

    // 简单置信带（仅用于显示）
    let unc = 1.0 + (1.0 - containment) * 1.5;
    result.ani_percentile = (
        (result.adjusted_ani - unc).max(0.0),
        (result.adjusted_ani + unc).min(100.0),
    );
    result.lambda_percentile = ((eff_cov - 0.1).max(0.0), eff_cov + 0.1);

    result
}

/// 把每条 contig 的 SyldbEntry 按基因组（genome_source 推导出的 id）合并成一个
/// SyldbEntry，tag 去重。这样 query/profile 都按"整基因组"而非"逐 contig"统计，
/// 这是降低假阴性最关键的一步。
/// 从 DB 条目中推断构建时使用的酶（取非空众数）。
pub(super) fn detect_db_enzyme(entries: &[SyldbEntry]) -> Option<String> {
    let mut counts: FxHashMap<String, usize> = FxHashMap::default();
    for e in entries {
        if !e.enzyme.is_empty() {
            *counts.entry(e.enzyme.clone()).or_insert(0) += 1;
        }
    }
    counts.into_iter().max_by_key(|(_, c)| *c).map(|(e, _)| e)
}

/// 从样本条目（.sylsp）中推断提取时使用的酶（取非空众数）。旧格式无此字段 → None。
pub(super) fn detect_sample_enzyme(entries: &[SylspEntry]) -> Option<String> {
    let mut counts: FxHashMap<String, usize> = FxHashMap::default();
    for e in entries {
        if !e.enzyme.is_empty() {
            *counts.entry(e.enzyme.clone()).or_insert(0) += 1;
        }
    }
    counts.into_iter().max_by_key(|(_, c)| *c).map(|(e, _)| e)
}

/// 把逗号分隔的酶字符串规范化为有序集合（去空白、去重、排序）。
pub(super) fn enzyme_set(s: &str) -> std::collections::BTreeSet<String> {
    s.split(',')
        .map(|x| x.trim())
        .filter(|x| !x.is_empty())
        .map(String::from)
        .collect()
}

/// DB 与样本的酶集合一致性检查。
/// - 集合相同（或任一侧缺失酶信息，如旧格式文件）→ 直接通过。
/// - 集合不同 → 打印醒目的 stderr 警告，列出两侧酶集合，并提示 DB 中缺失于样本的酶
///   会导致 containment 被压低（这些 tag 在样本中根本不存在）。
/// - 若 DB 含有样本完全缺失的酶：默认硬错误；`--allow-enzyme-mismatch` 可降级为警告继续。
///   （样本多出 DB 没有的酶只是浪费样本 tag，不硬错。）
pub(super) fn check_enzyme_compat(
    db_enzyme: Option<&str>,
    sample_enzyme: Option<&str>,
    allow_mismatch: bool,
    context: &str,
) -> Result<()> {
    let (db_str, sp_str) = match (db_enzyme, sample_enzyme) {
        (Some(d), Some(s)) if !d.is_empty() && !s.is_empty() => (d, s),
        _ => return Ok(()), // 任一侧无酶信息（旧格式），无法检查
    };
    let db_set = enzyme_set(db_str);
    let sp_set = enzyme_set(sp_str);
    if db_set == sp_set {
        return Ok(());
    }
    let missing: Vec<String> = db_set.difference(&sp_set).cloned().collect();
    let extra: Vec<String> = sp_set.difference(&db_set).cloned().collect();
    eprintln!("================ ENZYME MISMATCH ================");
    eprintln!(
        "{}: database enzymes = {{{}}}, sample enzymes = {{{}}}",
        context,
        db_set.iter().cloned().collect::<Vec<_>>().join(","),
        sp_set.iter().cloned().collect::<Vec<_>>().join(",")
    );
    if !missing.is_empty() {
        eprintln!("DB enzymes MISSING from sample sketch: {{{}}}. \
                  Containment/ANI for tags of these enzymes will be deflated (they can never match). \
                  Re-extract the sample with the same enzyme set as the database.",
                  missing.join(","));
    }
    if !extra.is_empty() {
        eprintln!(
            "Sample enzymes not in database: {{{}}} (those sample tags are simply unused).",
            extra.join(",")
        );
    }
    eprintln!("=================================================");
    if !missing.is_empty() && !allow_mismatch {
        return Err(anyhow!(
            "enzyme mismatch in {}: database requires {{{}}} but the sample sketch was extracted without them. \
             Re-extract the sample with matching enzymes, or pass --allow-enzyme-mismatch to proceed anyway",
            context, missing.join(",")
        ));
    }
    if !missing.is_empty() {
        eprintln!(
            "--allow-enzyme-mismatch set; continuing despite missing sample enzymes {{{}}}",
            missing.join(",")
        );
    }
    Ok(())
}

/// mismatch 模式需要数据库中存储的 tag 序列来生成 1-mismatch 邻居；
/// 用 --no-tag-seqs 构建的（或更旧版本的）数据库不含序列，应明确报错而非静默退化为 exact match。
pub(super) fn ensure_tag_seqs_for_mismatch(entries: &[SyldbEntry], mismatch: usize) -> Result<()> {
    if mismatch > 0 && entries.iter().any(|e| e.tag_seqs.is_none()) {
        return Err(anyhow!(
            "mismatch mode requires a database built with tag sequences; this database was built with --no-tag-seqs (or predates tag sequence storage). Rebuild the database without --no-tag-seqs or use --mismatch 0"
        ));
    }
    Ok(())
}

// ---- sketch-mode adapters: run k-mer sketches through the 2bRAD profiling engine ----

/// Self-describing "enzyme" string for sketch-mode inputs. Both the database and the
/// sample side derive it with the same rule, so the existing `check_enzyme_compat`
/// passes natively when c and k match (and hard-errors when they do not).
pub(super) fn sketch_enzyme_tag(c: usize, k: usize) -> String {
    format!("kmer_c{}_k{}", c, k)
}

/// Adapt a k-mer `GenomeSketch` into a `SyldbEntry` so the entire profiling engine
/// (per-genome aggregation, containment/ANI statistics, winner-take-all reassignment)
/// is reused unchanged. `aggregate_db_by_genome` downstream deduplicates `tags`.
/// Sketches store no tag sequences, so `tag_seqs` is None and only --mismatch 0 is valid.
pub(super) fn genome_sketch_to_syldb_entry(sketch: &GenomeSketch) -> SyldbEntry {
    SyldbEntry {
        sequence_id: sketch.file_name.clone(),
        tags: sketch.genome_kmers.clone(),
        tag_lengths: vec![sketch.k as u8; sketch.genome_kmers.len()],
        genome_source: sketch.file_name.clone(),
        tag_uniqueness: None,
        tag_seqs: None,
        enzyme: sketch_enzyme_tag(sketch.c, sketch.k),
        tag_positions: None, // k-mer sketch 无位置信息，anchor 置信度输出 NA
        seq_len: sketch.gn_size as u32,
    }
}

/// Load a sketch-mode sample file: either a single `SequencesSketch` or a merged
/// `Vec<SequencesSketch>` (same two-form deserialization as `view`).
pub(super) fn load_sequences_sketches(sample_path: &str) -> Result<Vec<SequencesSketch>> {
    let file = File::open(sample_path)
        .with_context(|| format!("Failed to open sample file: {}", sample_path))?;
    let reader = BufReader::with_capacity(100_000_000, file);
    if let Ok(sketch) = bincode::deserialize_from::<_, SequencesSketch>(reader) {
        return Ok(vec![sketch]);
    }
    // First attempt consumed the reader; reopen before trying the merged form.
    let file = File::open(sample_path)
        .with_context(|| format!("Failed to open sample file: {}", sample_path))?;
    let reader = BufReader::with_capacity(100_000_000, file);
    let sketches: Vec<SequencesSketch> = bincode::deserialize_from(reader)
        .with_context(|| format!(
            "Failed to deserialize sample sketch file (--sketch-mode expects SequencesSketch or Vec<SequencesSketch>): {}",
            sample_path
        ))?;
    Ok(sketches)
}

/// Per-sample view of a `SequencesSketch`: (sample source, k-mer counts, total observations).
/// The counts map is borrowed directly — it is NEVER expanded into per-observation
/// entries (real samples hold tens of millions of observations; expanding them would
/// explode memory).
pub(super) fn sketch_sample_view(
    sketch: &SequencesSketch,
) -> (String, &FxHashMap<Hash, u32>, usize) {
    let source = sketch
        .sample_name
        .clone()
        .unwrap_or_else(|| sketch.file_name.clone());
    let total = sketch.kmer_counts.values().map(|&c| c as usize).sum();
    (source, &sketch.kmer_counts, total)
}

pub(super) fn aggregate_db_by_genome(entries: Vec<SyldbEntry>) -> Vec<SyldbEntry> {
    let mut map: FxHashMap<String, SyldbEntry> = FxHashMap::default();
    // 每个基因组的 TGT 式 contig 累计偏移：第 i 条 contig 的 tag 位置统一加上
    // 之前所有 contig 长度之和，形成基因组级坐标。contig 到达顺序即 DB 文件顺序，确定。
    let mut contig_offset: FxHashMap<String, u64> = FxHashMap::default();
    // 任一 contig 缺位置信息（v1 旧库）则整个基因组的位置索引作废（None）
    let mut pos_invalid: std::collections::HashSet<String> = std::collections::HashSet::new();
    for e in entries {
        let gid = extract_genome_id_from_path(&e.genome_source).to_string();
        let off = *contig_offset.get(&gid).unwrap_or(&0);
        contig_offset.insert(gid.clone(), off + e.seq_len as u64);
        let agg = map.entry(gid.clone()).or_insert_with(|| SyldbEntry {
            sequence_id: gid.clone(),
            tags: Vec::new(),
            tag_lengths: Vec::new(),
            genome_source: e.genome_source.clone(),
            tag_uniqueness: None,
            tag_seqs: None,
            enzyme: e.enzyme.clone(),
            tag_positions: None,
            seq_len: 0,
        });
        agg.seq_len += e.seq_len;
        match &e.tag_positions {
            Some(pos) if !pos_invalid.contains(&gid) => {
                agg.tag_positions.get_or_insert_with(Vec::new).extend(
                    pos.iter()
                        .map(|&p| (off + p as u64).min(u32::MAX as u64) as u32),
                );
            }
            _ => {
                pos_invalid.insert(gid.clone());
                agg.tag_positions = None;
            }
        }
        agg.tags.extend(e.tags);
        agg.tag_lengths.extend(e.tag_lengths);
        if let Some(e_seqs) = e.tag_seqs.as_ref() {
            agg.tag_seqs
                .get_or_insert_with(Vec::new)
                .extend(e_seqs.iter().cloned());
        }
    }
    let mut out: Vec<SyldbEntry> = map.into_values().collect();
    for e in &mut out {
        // 按 (hash, length, seq) 去重，保证多酶模式下同一 hash 的不同长度 tag 不被错误合并；
        // 位置是随行数据（重复 tag 保留较小位置），不参与去重判定。
        let n = e.tags.len();
        let seqs = e.tag_seqs.as_deref();
        let poss = e.tag_positions.as_deref();
        let mut quads: Vec<(Hash, u8, TagHash, u32)> = Vec::with_capacity(n);
        for i in 0..n {
            let seq = seqs.and_then(|s| s.get(i).cloned()).unwrap_or_default();
            let pos = poss.and_then(|p| p.get(i).copied()).unwrap_or(u32::MAX);
            quads.push((e.tags[i], e.tag_lengths[i], seq, pos));
        }
        quads.sort_unstable_by(|a, b| (a.0, a.1, &a.2, a.3).cmp(&(b.0, b.1, &b.2, b.3)));
        quads.dedup_by(|next, prev| next.0 == prev.0 && next.1 == prev.1 && next.2 == prev.2);
        e.tags = quads.iter().map(|q| q.0).collect();
        e.tag_lengths = quads.iter().map(|q| q.1).collect();
        if e.tag_seqs.is_some() {
            e.tag_seqs = Some(quads.iter().map(|q| q.2.clone()).collect());
        }
        if e.tag_positions.is_some() {
            e.tag_positions = Some(quads.iter().map(|q| q.3).collect());
        }
    }
    out
}

/// 统计样本中每个 tag 的出现次数（覆盖度/重数）。之前的实现把重数压成 1，
/// 导致无法估计覆盖度 lambda。
pub(super) fn sample_tag_counts(sample_entries: &[SylspEntry]) -> FxHashMap<Hash, u32> {
    let mut counts: FxHashMap<Hash, u32> = FxHashMap::default();
    for e in sample_entries {
        *counts.entry(e.tag).or_insert(0) += 1;
    }
    counts
}

pub(super) fn sample_tag_counts_ref(sample_entries: &[&SylspEntry]) -> FxHashMap<Hash, u32> {
    let mut counts: FxHashMap<Hash, u32> = FxHashMap::default();
    for e in sample_entries {
        *counts.entry(e.tag).or_insert(0) += 1;
    }
    counts
}

// ---- mm1 邻居哈希缓存（profile 热路径） ----

/// 预计算的 1-mismatch 邻居哈希缓存，与聚合后的 db_entries 逐条对齐。
/// 纯内存侧结构（不序列化）：mm1 下每次 lookup 都重新生成 ~3ℓ 个 canonical 邻居
/// 哈希（重新 canonicalize + FNV）是主要开销，这里在样本处理前一次性并行算好。
pub(super) struct MismatchNeighborCache {
    entries: Vec<EntryNeighbors>,
}

/// 单个 db entry 的邻居缓存：扁平哈希数组 + 每个 tag 的起止偏移（cache-friendly）。
/// `offsets` 为空表示该 entry 没有 tag 序列（旧 DB），mm1 查询保持 exact-only。
pub(super) struct EntryNeighbors {
    hashes: Vec<Hash>,
    offsets: Vec<u32>, // len == tags.len() + 1
}

impl MismatchNeighborCache {
    /// 并行构建缓存；entry 缺 tag_seqs 时记为空（保持旧 DB 的 exact-only 语义）。
    pub(super) fn build(db_entries: &[SyldbEntry]) -> Self {
        let entries: Vec<EntryNeighbors> = db_entries
            .par_iter()
            .map(|entry| {
                let mut hashes = Vec::new();
                let mut offsets = Vec::new();
                if let Some(seqs) = &entry.tag_seqs {
                    offsets.reserve(entry.tags.len() + 1);
                    offsets.push(0u32);
                    for i in 0..entry.tags.len() {
                        if let Some(seq) = seqs.get(i) {
                            hashes.extend(one_mismatch_canonical_hashes(seq));
                        }
                        offsets.push(hashes.len() as u32);
                    }
                }
                EntryNeighbors { hashes, offsets }
            })
            .collect();
        let total_tags: usize = db_entries.iter().map(|e| e.tags.len()).sum();
        let total_hashes: usize = entries.iter().map(|e| e.hashes.len()).sum();
        let approx_mb = (total_hashes * std::mem::size_of::<Hash>()
            + entries.iter().map(|e| e.offsets.len() * 4).sum::<usize>())
            as f64
            / 1e6;
        eprintln!(
            "Built 1-mismatch neighbor cache: {} tags, {} neighbor hashes (~{:.1} MB)",
            total_tags, total_hashes, approx_mb
        );
        MismatchNeighborCache { entries }
    }

    /// 取 (entry_idx, tag_idx) 的预计算邻居；无序列信息时返回 None（exact-only）。
    /// 邻居顺序与 one_mismatch_canonical_hashes 的输出完全一致。
    #[inline]
    pub(super) fn get(&self, entry_idx: usize, tag_idx: usize) -> Option<&[Hash]> {
        let entry = self.entries.get(entry_idx)?;
        if entry.offsets.is_empty() {
            return None;
        }
        let start = *entry.offsets.get(tag_idx)? as usize;
        let end = *entry.offsets.get(tag_idx + 1)? as usize;
        Some(&entry.hashes[start..end])
    }
}

/// 查询一个参考 tag 在样本中的覆盖度。`mismatch=0` 时精确匹配；`mismatch=1` 时额外检查
/// 该参考 tag 的所有 canonical 1-mismatch 邻居（`neighbor_hashes`，通常来自
/// `MismatchNeighborCache`）。优先返回 exact match 的计数，若不存在则
/// 返回第一个命中的 neighbor 计数（避免同一参考 tag 被多个样本 tag 重复计数）。
pub(super) fn lookup_tag_coverage(
    tag_hash: Hash,
    neighbor_hashes: Option<&[Hash]>,
    sample_counts: &FxHashMap<Hash, u32>,
    mismatch: usize,
) -> Option<u32> {
    if let Some(&c) = sample_counts.get(&tag_hash) {
        if c > 0 {
            return Some(c);
        }
    }
    if mismatch == 0 {
        return None;
    }
    for &neighbor_hash in neighbor_hashes? {
        if let Some(&c) = sample_counts.get(&neighbor_hash) {
            if c > 0 {
                return Some(c);
            }
        }
    }
    None
}

/// 无预计算缓存时的便捷封装（query 等低频路径）：exact 未命中且 mismatch>0 时才
/// 现算 1-mismatch 邻居，语义与先预生成再查表完全一致。
pub(super) fn lookup_tag_coverage_regen(
    tag_hash: Hash,
    tag_seq: Option<&TagHash>,
    sample_counts: &FxHashMap<Hash, u32>,
    mismatch: usize,
) -> Option<u32> {
    if mismatch == 0 {
        return lookup_tag_coverage(tag_hash, None, sample_counts, mismatch);
    }
    match sample_counts.get(&tag_hash) {
        Some(&c) if c > 0 => Some(c),
        _ => {
            let neighbors = one_mismatch_canonical_hashes(tag_seq?);
            lookup_tag_coverage(tag_hash, Some(&neighbors), sample_counts, mismatch)
        }
    }
}

// ---- read error rate 估计（--mismatch 1 的 error-aware ANI 反推） ----

/// e 估计要求候选基因组至少有这么多个 exact-match tag，否则噪声太大。
const MIN_TAGS_FOR_ERROR_EST: usize = 100;
/// 用于 e 估计的"近同一基因组"阈值：mm0 模型 ANI ≥ 此值的基因组才用于估计。
/// 保守取 0.98：更趋异的基因组会把真实分歧 a 误当成错误 e（a/e 混淆）。
const ERROR_EST_MIN_ANI: f64 = 0.98;
/// 没有基因组达到 ERROR_EST_MIN_ANI 时，退而使用的 top-N 候选（按 exact containment）。
const ERROR_EST_TOP_N: usize = 5;
/// 估计出的 e 上限（超出视为估计失败迹象，截断并告警）。
const MAX_READ_ERROR_RATE: f64 = 0.5;

/// 由按长度类汇总的 (exact 命中 read 数 E_l, mm1 命中 read 数 M_l) 估计 per-base read error rate。
///
/// 模型：对近同一基因组（a≈1），每条 read 上的同源 tag 以 per-base 概率 q = a(1-e) ≈ 1-e
/// 被观察到，故按 read 计数 E[mm1]/E[exact] = ℓ(1-q)/q，即
///   q_l = ℓ·E_l / (ℓ·E_l + M_l)，e_l = M_l / (ℓ·E_l + M_l)。
/// 按 read（覆盖度重数）计数而非 distinct tag：每条 read 是独立抽样，比例不受覆盖度
/// 影响；若按 tag 存在性计数，多覆盖 tag 只要有一条无错 read 就记为 exact，会系统性
/// 低估 e。跨长度类以 exact read 数加权合并为全局 e。
/// 返回 None 表示无法估计（调用方回退 e=0）。
pub(super) fn pooled_error_rate(classes: &FxHashMap<u8, (u64, u64)>) -> Option<f64> {
    let mut weighted_e = 0.0;
    let mut total_exact = 0u64;
    let mut total_mm1 = 0u64;
    for (&len, &(exact, mm1)) in classes {
        total_exact += exact;
        total_mm1 += mm1;
        if exact == 0 {
            continue;
        }
        let l = len as f64;
        let e_l = mm1 as f64 / (l * exact as f64 + mm1 as f64);
        weighted_e += exact as f64 * e_l;
    }
    if total_exact < MIN_TAGS_FOR_ERROR_EST as u64 {
        return None; // tag 太少，估计不可靠
    }
    if total_mm1 == 0 {
        return Some(0.0); // 没有 mm1-only 命中：e≈0（也可能全基因组 exact，属正常）
    }
    Some(weighted_e / total_exact as f64)
}

/// 从 top 候选基因组估计样本的 per-base read error rate e（--mismatch 1 专用）。
///
/// 候选选择：先取 mm0 模型 ANI ≥ ERROR_EST_MIN_ANI 的基因组（保守，减少 a/e 混淆）；
/// 若无，退到 exact containment 最高的前 ERROR_EST_TOP_N 个。对这些基因组统计每个参考
/// tag 是 exact 命中还是 mm1-only 命中，交给 `pooled_error_rate`。
/// 估计不可行（无候选 / tag 太少）时返回 0.0 并打日志 —— 即退化为旧的未校正行为。
pub(super) fn estimate_read_error_rate(
    db_entries: &[SyldbEntry],
    sample_counts: &FxHashMap<Hash, u32>,
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> f64 {
    // 第一遍：计算每个基因组的 exact containment 与 mm0-ANI（按主导长度类）。
    // par_iter 对切片是 indexed iterator，collect 保持与串行一致的顺序。
    let mut scored: Vec<(f64, usize)> = db_entries // (exact containment, entry index)
        .par_iter()
        .enumerate()
        .filter_map(|(idx, db_entry)| {
            if db_entry.tags.is_empty() || db_entry.tag_seqs.is_none() {
                return None;
            }
            let n_exact = db_entry
                .tags
                .iter()
                .filter(|t| sample_counts.get(*t).is_some_and(|&c| c > 0))
                .count();
            let c0 = n_exact as f64 / db_entry.tags.len() as f64;
            if c0 > 0.0 {
                Some((c0, idx))
            } else {
                None
            }
        })
        .collect();
    if scored.is_empty() {
        eprintln!("Read error rate: no genomes with exact matches; falling back to e=0 (uncorrected mm1 ANI)");
        return 0.0;
    }

    // 主导长度类（按 tag 数）用于 mm0-ANI 粗估。
    let dominant_len = |entry: &SyldbEntry| -> usize {
        let mut by_len: FxHashMap<u8, usize> = FxHashMap::default();
        for &l in &entry.tag_lengths {
            *by_len.entry(l).or_insert(0) += 1;
        }
        by_len
            .into_iter()
            .max_by_key(|(_, n)| *n)
            .map(|(l, _)| l as usize)
            .unwrap_or(K as usize)
    };

    let mut selected: Vec<usize> = scored
        .iter()
        .filter(|(c0, idx)| {
            c0.powf(1.0 / dominant_len(&db_entries[*idx]) as f64) >= ERROR_EST_MIN_ANI
        })
        .map(|(_, idx)| *idx)
        .collect();
    if selected.is_empty() {
        // 没有近同一基因组：退到 exact containment 最高的 top-N，并在日志中提示
        // 此时 e 可能与真实分歧 a 混淆（趋异群落中应谨慎解释）。
        scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        selected = scored
            .iter()
            .take(ERROR_EST_TOP_N)
            .map(|(_, idx)| *idx)
            .collect();
        eprintln!("Read error rate: no genome with mm0-ANI >= {:.0}%; using top {} genomes by exact containment (e may be confounded with true divergence)",
                  ERROR_EST_MIN_ANI * 100.0, selected.len());
    }

    // 第二遍：对候选基因组逐 tag 统计 exact / mm1 命中的 read 数（按长度类）。
    // 一个样本 tag 若是多个候选 ref tag 的邻居会被重复计入 M，这种情况罕见，对比例影响可忽略。
    let mut classes: FxHashMap<u8, (u64, u64)> = FxHashMap::default();
    for &idx in &selected {
        let entry = &db_entries[idx];
        let tag_seqs = entry.tag_seqs.as_ref().unwrap();
        for (i, tag) in entry.tags.iter().enumerate() {
            let len = entry.tag_lengths.get(i).copied().unwrap_or(K as u8);
            let c_exact = sample_counts.get(tag).copied().unwrap_or(0) as u64;
            let mut c_mm1 = 0u64;
            // 优先用预计算缓存；无缓存（query 等路径）时保持原来的现算行为。
            match neighbor_cache.and_then(|cache| cache.get(idx, i)) {
                Some(neighbors) => {
                    for &h in neighbors {
                        if let Some(&c) = sample_counts.get(&h) {
                            c_mm1 += c as u64;
                        }
                    }
                }
                None => {
                    if let Some(seq) = tag_seqs.get(i) {
                        for h in one_mismatch_canonical_hashes(seq) {
                            if let Some(&c) = sample_counts.get(&h) {
                                c_mm1 += c as u64;
                            }
                        }
                    }
                }
            }
            let e = classes.entry(len).or_insert((0, 0));
            e.0 += c_exact;
            e.1 += c_mm1;
        }
    }

    match pooled_error_rate(&classes) {
        Some(e) if e > MAX_READ_ERROR_RATE => {
            eprintln!("Read error rate: estimated e={:.4} exceeds {:.2}; clamping (estimate likely unreliable)",
                      e, MAX_READ_ERROR_RATE);
            MAX_READ_ERROR_RATE
        }
        Some(e) => {
            eprintln!(
                "Read error rate: estimated e={:.4} from {} candidate genome(s)",
                e,
                selected.len()
            );
            e
        }
        None => {
            eprintln!("Read error rate: too few matched tags to estimate; falling back to e=0 (uncorrected mm1 ANI)");
            0.0
        }
    }
}

/// 决定一次比对实际使用的 read error rate：
/// `--no-error-correction` → 0（旧行为）；`--read-error-rate` → 固定值；
/// 否则（仅 mismatch=1）用 `estimate_read_error_rate` 的数据驱动估计。mismatch=0 恒为 0。
pub(super) fn sample_error_rate(
    db_entries: &[SyldbEntry],
    sample_counts: &FxHashMap<Hash, u32>,
    mismatch: usize,
    override_e: Option<f64>,
    no_error_correction: bool,
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> f64 {
    if mismatch == 0 || no_error_correction {
        return 0.0;
    }
    if let Some(e) = override_e {
        eprintln!(
            "Read error rate: using fixed e={:.4} from --read-error-rate",
            e
        );
        return e.clamp(0.0, MAX_READ_ERROR_RATE);
    }
    estimate_read_error_rate(db_entries, sample_counts, neighbor_cache)
}

/// 每个样本源计算一次 read error rate（初始 pass 与重分配 pass 的输入相同，
/// 原来两边各估一次；现在由 profile 编排层算好并下传，估计日志也只打一次）。
pub(super) fn per_source_error_rates(
    db_entries: &[SyldbEntry],
    sample_entries: &[SylspEntry],
    mismatch: usize,
    read_error_rate: Option<f64>,
    no_error_correction: bool,
    neighbor_cache: Option<&MismatchNeighborCache>,
) -> FxHashMap<String, f64> {
    let mut groups: FxHashMap<&str, Vec<&SylspEntry>> = FxHashMap::default();
    for entry in sample_entries {
        groups
            .entry(entry.sample_source.as_str())
            .or_default()
            .push(entry);
    }
    groups
        .into_iter()
        .map(|(source, entries)| {
            let counts = sample_tag_counts_ref(&entries);
            let e = sample_error_rate(
                db_entries,
                &counts,
                mismatch,
                read_error_rate,
                no_error_correction,
                neighbor_cache,
            );
            (source.to_string(), e)
        })
        .collect()
}

pub(super) fn filter_results(
    result: &QueryResult,
    min_ani: Option<f64>,
    min_tags_genome: usize,
) -> bool {
    // 只按 sylph 的方式过滤：有命中、基因组足够大、且（覆盖度校正后的）ANI 达标。
    if result.shared_tags == 0 {
        return false;
    }
    if result.ref_tags < min_tags_genome {
        return false;
    }
    let effective_min_ani = min_ani.unwrap_or(MIN_ANI);
    result.adjusted_ani >= effective_min_ani
}

// profile 专用过滤（阈值更严，但同样依赖覆盖度校正后的 ANI）
pub(super) fn filter_results_for_profile(
    result: &QueryResult,
    min_ani: Option<f64>,
    min_shared_tags: usize,
    min_tags_genome: usize,
) -> bool {
    if result.shared_tags == 0 {
        return false;
    }
    if result.ref_tags < min_tags_genome {
        return false;
    }
    if result.shared_tags < min_shared_tags {
        return false;
    }
    let effective_min_ani = min_ani.unwrap_or(PROFILE_MIN_ANI);
    result.adjusted_ani >= effective_min_ani
}
