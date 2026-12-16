use super::*;

pub(super) fn profile(args: ProfileArgs) -> Result<()> {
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
    if args.gscore_threshold < 0.0 {
        return Err(anyhow!("--gscore-threshold cannot be negative"));
    }
    if args.min_eff_coverage < 0.0 {
        return Err(anyhow!("--min-eff-coverage cannot be negative"));
    }

    // sketch 模式下 mismatch 需要 tag 序列生成 1-mismatch 邻居，而 k-mer sketch 不存序列。
    // 该检查必须在任何文件 IO / 线程池初始化之前，保证快速失败。
    if args.sketch_mode && args.mismatch != 0 {
        return Err(anyhow!(
            "--sketch-mode requires --mismatch 0: k-mer sketches (.db/.sp) do not store tag sequences, so 1-mismatch neighbor generation is impossible"
        ));
    }

    // 处理minimum_ani参数：如果没有传入参数，使用默认值
    let effective_min_ani = args.minimum_ani.unwrap_or(PROFILE_MIN_ANI);
    let min_eff_coverage = args.min_eff_coverage;
    let min_shared_tags = args.min_shared_tags;
    let min_tags_genome = args.min_tags_genome;
    eprintln!("Using minimum ANI threshold: {:.1}%", effective_min_ani);
    eprintln!("Using minimum shared tags threshold: {}", min_shared_tags);
    eprintln!(
        "Using minimum tags per genome threshold: {}",
        min_tags_genome
    );
    if min_eff_coverage > 0.0 {
        eprintln!(
            "Using minimum effective coverage threshold: {:.2}",
            min_eff_coverage
        );
    }

    // 优化线程池配置 - 采用 sylph 的策略
    let _max_ram = args.threads * 2; // 简单的内存限制，每线程2GB
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .context("Failed to initialize thread pool")?;

    // 一次性读取并缓存数据库文件 - 优化大文件读取
    eprintln!("Loading database file: {}", args.db_file);

    let db_file = File::open(&args.db_file)
        .with_context(|| format!("Failed to open database file: {}", args.db_file))?;
    let db_reader = BufReader::with_capacity(100_000_000, db_file); // 100MB 缓冲区
    let cached_db_entries: Vec<SyldbEntry> = if args.sketch_mode {
        // sketch 模式：.db 是 Vec<GenomeSketch>，逐条适配成 SyldbEntry
        let genome_sketches: Vec<GenomeSketch> = bincode::deserialize_from(db_reader)
            .with_context(|| format!("Failed to deserialize sketch database file (--sketch-mode expects Vec<GenomeSketch>): {}", args.db_file))?;
        genome_sketches
            .iter()
            .map(genome_sketch_to_syldb_entry)
            .collect()
    } else {
        read_syldb(db_reader)
            .with_context(|| format!("Failed to deserialize database file: {}", args.db_file))?
    };
    // 关键：按基因组聚合所有 contig（去重 tag），整个 profile 流程按"整基因组"统计
    let cached_db_entries = aggregate_db_by_genome(cached_db_entries);

    eprintln!(
        "Cached {} genomes from database (after aggregating contigs)",
        cached_db_entries.len()
    );
    let db_enzyme = detect_db_enzyme(&cached_db_entries);
    if let Some(enzyme) = &db_enzyme {
        eprintln!("Database enzyme: {}", enzyme);
    }
    ensure_tag_seqs_for_mismatch(&cached_db_entries, args.mismatch)?;

    // mm1 热路径优化：在处理任何样本之前，一次性并行预计算所有 DB tag 的
    // 1-mismatch 邻居哈希（纯内存侧结构，与聚合后的 cached_db_entries 对齐）。
    // sketch 模式不存 tag 序列且强制 mm0，无需缓存。
    let neighbor_cache: Option<MismatchNeighborCache> = if args.mismatch > 0 && !args.sketch_mode {
        Some(MismatchNeighborCache::build(&cached_db_entries))
    } else {
        None
    };

    // 一次性读取并缓存所有样本文件 - 优化大文件读取
    eprintln!("Loading sample files: {}", args.sample_file);
    let sample_files: Vec<String> = if args.sample_file.ends_with(".txt") {
        read_sample_list(&args.sample_file)?
    } else {
        vec![args.sample_file.clone()]
    };

    let mut cached_sample_entries: FxHashMap<String, Vec<SylspEntry>> = FxHashMap::default();
    let mut cached_sample_sketches: FxHashMap<String, Vec<SequencesSketch>> = FxHashMap::default();
    for sample_path in &sample_files {
        if args.sketch_mode {
            // sketch 模式：.sp 是 SequencesSketch（或合并的 Vec<SequencesSketch>）。
            // kmer_counts 保持 map 形式驻留，绝不展开成逐条观测（大样本会爆内存）。
            let sketches = load_sequences_sketches(sample_path)?;
            let total_kmers: usize = sketches.iter().map(|s| s.kmer_counts.len()).sum();
            eprintln!(
                "Cached {} sketch(es) with {} distinct k-mers from {}",
                sketches.len(),
                total_kmers,
                sample_path
            );
            cached_sample_sketches.insert(sample_path.clone(), sketches);
        } else {
            let sample_file = File::open(sample_path)
                .with_context(|| format!("Failed to open sample file: {}", sample_path))?;
            let sample_reader = BufReader::with_capacity(100_000_000, sample_file); // 100MB 缓冲区
            let sample_entries: Vec<SylspEntry> = bincode::deserialize_from(sample_reader)
                .with_context(|| format!("Failed to deserialize sample file: {}", sample_path))?;
            cached_sample_entries.insert(sample_path.clone(), sample_entries);
        }
    }
    eprintln!("Cached {} sample files", sample_files.len());

    // 酶集合一致性检查：在并行流程开始前，对每个样本 sketch 与 DB 比较
    // （query_single_file_with_cached_db 的 Result 会被 `if let Ok` 吞掉，硬错误必须放在这里）。
    // sketch 模式下两侧都用 sketch_enzyme_tag 生成自描述串，c/k 一致即天然通过。
    for sample_path in &sample_files {
        if args.sketch_mode {
            if let Some(sketches) = cached_sample_sketches.get(sample_path) {
                for sketch in sketches {
                    let sample_enzyme = sketch_enzyme_tag(sketch.c, sketch.k);
                    check_enzyme_compat(
                        db_enzyme.as_deref(),
                        Some(&sample_enzyme),
                        args.allow_enzyme_mismatch,
                        sample_path,
                    )?;
                }
            }
        } else if let Some(entries) = cached_sample_entries.get(sample_path) {
            check_enzyme_compat(
                db_enzyme.as_deref(),
                detect_sample_enzyme(entries).as_deref(),
                args.allow_enzyme_mismatch,
                sample_path,
            )?;
        }
    }

    // 从缓存的数据库构建基因组映射关系
    let genome_mapping = build_genome_mapping_from_cache(&cached_db_entries);

    // 创建输出写入器
    let mut writer = create_multi_writer(&args.out_file_name)?;

    // 存储所有样本的结果 - 预分配容量，使用 Mutex 保护
    let all_results = Arc::new(Mutex::new(
        FxHashMap::<(String, String), GenomeProfileResult>::default(),
    ));

    // 采用 sylph 的简化并行处理策略
    let step = usize::max(
        args.threads / 3 + 1,
        usize::min(sample_files.len(), args.threads),
    );
    let chunks: Vec<Vec<String>> = sample_files
        .chunks(step)
        .map(|chunk| chunk.to_vec())
        .collect();

    // 使用 sylph 风格的分块处理，集成k-mer重新分配机制
    chunks.into_iter().for_each(|chunk| {
        chunk.into_par_iter().for_each(|sample_file| {
            // 每个样本源只估计一次 read error rate：初始 pass 与重分配 pass 的
            // 输入（db_entries、sample_counts、mismatch）完全相同，原来两边各估一次。
            // sketch 模式强制 mm0（error rate 恒为 0），无需此表。
            let error_rates: FxHashMap<String, f64> = if args.sketch_mode {
                FxHashMap::default()
            } else {
                match cached_sample_entries.get(&sample_file) {
                    Some(entries) if !entries.is_empty() => per_source_error_rates(
                        &cached_db_entries,
                        entries,
                        args.mismatch,
                        args.read_error_rate,
                        args.no_error_correction,
                        neighbor_cache.as_ref(),
                    ),
                    _ => FxHashMap::default(),
                }
            };
            // 第一阶段：计算初步结果（不使用重新分配）
            let initial_results_opt: Option<Vec<QueryResult>> = if args.sketch_mode {
                // sketch 模式：每个 SequencesSketch 是一个样本，直接借用 kmer_counts，
                // 不展开成逐条观测。
                cached_sample_sketches.get(&sample_file).map(|sketches| {
                    let results: Vec<QueryResult> = sketches
                        .par_iter()
                        .filter(|s| !s.kmer_counts.is_empty())
                        .flat_map(|sketch| {
                            let (sample_source, sample_counts, total_sample_tags) =
                                sketch_sample_view(sketch);
                            eprintln!(
                                "Processing sample sketch: {} with {} distinct k-mers",
                                sample_source,
                                sample_counts.len()
                            );
                            // sketch 模式强制 mm0，error rate 恒为 0
                            let error_rate = sample_error_rate(
                                &cached_db_entries,
                                sample_counts,
                                args.mismatch,
                                args.read_error_rate,
                                args.no_error_correction,
                                None,
                            );
                            query_one_sample_with_cached_db(
                                &sample_source,
                                sample_counts,
                                total_sample_tags,
                                &args.db_file,
                                &cached_db_entries,
                                effective_min_ani,
                                args.mismatch,
                                min_shared_tags,
                                min_tags_genome,
                                error_rate,
                                None,
                            )
                        })
                        .collect();
                    results
                })
            } else {
                query_single_file_with_cached_db(
                    &sample_file,
                    &args.db_file,
                    &cached_db_entries,
                    &cached_sample_entries,
                    effective_min_ani,
                    args.mismatch,
                    min_shared_tags,
                    min_tags_genome,
                    &error_rates,
                    neighbor_cache.as_ref(),
                )
                .ok()
            };

            if let Some(initial_results) = initial_results_opt {
                // 按ANI排序
                let mut initial_results = initial_results;
                initial_results.sort_by(|a, b| {
                    b.adjusted_ani
                        .total_cmp(&a.adjusted_ani)
                        .then_with(|| a.sample_file.cmp(&b.sample_file))
                        .then_with(|| a.genome_file.cmp(&b.genome_file))
                        .then_with(|| a.contig_name.cmp(&b.contig_name))
                });

                // 第二阶段：构建winner table并重新分配（模仿sylph的两阶段处理）
                eprintln!(
                    "{} taxonomic profiling; reassigning tags for {} genomes...",
                    sample_file,
                    initial_results.len()
                );

                // 构建winner table
                let (winner_map, interner) =
                    build_winner_table(&initial_results, &cached_db_entries, true); // 启用日志

                // 使用winner table重新计算结果。
                // sketch 模式下没有 SylspEntry 列表；recalculate_abundances_after_reassignment
                // 只用结果、不读样本条目，传空切片即可。
                let empty_sample_entries: &[SylspEntry] = &[];
                let sample_entries_opt: Option<&[SylspEntry]> = if args.sketch_mode {
                    Some(empty_sample_entries)
                } else {
                    cached_sample_entries
                        .get(&sample_file)
                        .map(|v| v.as_slice())
                };
                if let Some(sample_entries) = sample_entries_opt {
                    let mut reassigned_results = if args.sketch_mode {
                        let sketches = cached_sample_sketches
                            .get(&sample_file)
                            .expect("sample sketch cache populated during loading");
                        // 初始结果索引（与 recalculate_with_winner_table 内部一致）
                        let initial_by_contig: FxHashMap<&str, &QueryResult> = initial_results
                            .iter()
                            .map(|r| (r.contig_name.as_str(), r))
                            .collect();
                        let mut out = Vec::new();
                        for sketch in sketches {
                            if sketch.kmer_counts.is_empty() {
                                continue;
                            }
                            let (sample_source, sample_counts, total_sample_tags) =
                                sketch_sample_view(sketch);
                            // sketch 模式强制 mm0，error rate 恒为 0
                            let error_rate = sample_error_rate(
                                &cached_db_entries,
                                sample_counts,
                                args.mismatch,
                                args.read_error_rate,
                                args.no_error_correction,
                                None,
                            );
                            let mut res = recalculate_one_sample_with_winner_table(
                                &sample_source,
                                sample_counts,
                                total_sample_tags,
                                &cached_db_entries,
                                &winner_map,
                                &interner,
                                effective_min_ani,
                                false,
                                args.mismatch,
                                min_shared_tags,
                                min_tags_genome,
                                error_rate,
                                None,
                                &initial_by_contig,
                                args.reassign_protection,
                            );
                            out.append(&mut res);
                        }
                        out
                    } else {
                        recalculate_with_winner_table(
                            &cached_db_entries,
                            sample_entries,
                            &winner_map,
                            &interner,
                            effective_min_ani,
                            false,
                            args.mismatch,
                            min_shared_tags,
                            min_tags_genome,
                            &error_rates,
                            neighbor_cache.as_ref(),
                            &initial_results,
                            args.reassign_protection,
                        )
                    };

                    // 第三阶段：过滤过度重新分配的基因组
                    reassigned_results = filter_over_reassigned_genomes(
                        &initial_results,
                        &reassigned_results,
                        effective_min_ani,
                        K,
                    );

                    // 第四阶段：重新计算丰度
                    recalculate_abundances_after_reassignment(
                        &mut reassigned_results,
                        sample_entries,
                    );

                    eprintln!(
                        "{} has {} genomes passing profiling threshold after reassignment.",
                        sample_file,
                        reassigned_results.len()
                    );

                    // 按基因组ID分组结果 - 修复：确保每个样本源都被正确处理
                    for result in reassigned_results {
                        if let Some((genome_id, _)) = genome_mapping.get(&result.contig_name) {
                            // 关键修复：使用实际的样本源ID作为key的一部分
                            let key = (genome_id.clone(), result.sample_file.clone());
                            let mut all_results = all_results.lock().unwrap();
                            let entry = all_results.entry(key).or_insert_with(|| {
                                GenomeProfileResult {
                                    genome_id: genome_id.clone(),
                                    sample_id: result.sample_file.clone(), // 这里保存的是实际的样本源ID
                                    file_path: sample_file.clone(),
                                    adjusted_ani: 0.0,
                                    taxonomic_abundance: 0.0,
                                    sequence_abundance: 0.0,
                                    common_tags: 0,
                                    total_tags: 0,
                                    eff_cov: 0.0,
                                    anchor: None,
                                }
                            });

                            // 累加标签数
                            entry.common_tags += result.shared_tags;
                            entry.total_tags += result.ref_tags;
                            entry.eff_cov += result.eff_cov;

                            // 使用共享标签数作为权重计算加权平均ANI
                            if entry.common_tags > 0 {
                                entry.adjusted_ani = (entry.adjusted_ani
                                    * (entry.common_tags - result.shared_tags) as f64
                                    + result.adjusted_ani * result.shared_tags as f64)
                                    / entry.common_tags as f64;
                            }
                        }
                    }
                }
            }
        });
    });

    // 收集所有基因组ID
    let mut all_genomes: HashSet<String> = HashSet::new();
    for entry in genome_mapping.values() {
        all_genomes.insert(entry.0.clone());
    }

    // 转换为向量以便排序和分组
    let results: Vec<_> = all_results.lock().unwrap().values().cloned().collect();

    // 按样本分组计算丰度
    let mut sample_groups: HashMap<String, Vec<GenomeProfileResult>> = HashMap::new();
    for result in results {
        // 使用实际的样本来源而不是文件名
        sample_groups
            .entry(result.sample_id.clone())
            .or_default()
            .push(result);
    }

    // anchor 置信度后处理所需的索引：结果中的 genome_id（= 基因组文件名，见
    // build_genome_mapping_from_cache）→ 聚合 DB 条目下标；
    // 样本来源 → tag 重数表（与 query 路径的 containment 判定同语义）。
    let entry_idx_by_gid: FxHashMap<String, usize> = cached_db_entries
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let gid = std::path::Path::new(&e.genome_source)
                .file_name()
                .and_then(|s| s.to_str())
                .map(|s| s.to_string())
                .unwrap_or_else(|| e.genome_source.clone());
            (gid, i)
        })
        .collect();
    let mut counts_by_source: FxHashMap<String, FxHashMap<Hash, u32>> = FxHashMap::default();
    if !args.sketch_mode {
        for entries in cached_sample_entries.values() {
            for e in entries {
                *counts_by_source
                    .entry(e.sample_source.clone())
                    .or_default()
                    .entry(e.tag)
                    .or_insert(0) += 1;
            }
        }
    }

    // 采用 sylph 的简单策略 - 顺序计算丰度，避免复杂的并行迭代器组合
    for (sample_id, group) in sample_groups.iter_mut() {
        // 按ANI排序（参考sylph的排序机制）
        group.sort_by(|a, b| {
            b.adjusted_ani
                .total_cmp(&a.adjusted_ani)
                .then_with(|| a.sample_id.cmp(&b.sample_id))
                .then_with(|| a.genome_id.cmp(&b.genome_id))
        });

        // 过滤掉不符合profile要求的genome（依赖覆盖度校正后的 ANI + 基因组大小 + 最小共享 tag 数 + effective coverage）
        group.retain(|r| {
            r.common_tags > 0
                && r.common_tags >= min_shared_tags
                && r.adjusted_ani >= effective_min_ani
                && r.total_tags >= min_tags_genome
                && r.eff_cov >= min_eff_coverage
        });

        // anchor 置信度后处理：只对通过过滤的 (genome, sample) 对计算，开销可忽略。
        // 数据库无位置索引（v1 旧库）或 sketch 模式时 anchor 保持 None，输出 NA。
        if let Some(sample_counts) = counts_by_source.get(sample_id) {
            for result in group.iter_mut() {
                if let Some(&ei) = entry_idx_by_gid.get(&result.genome_id) {
                    result.anchor = anchor_confidence(
                        &cached_db_entries[ei],
                        ei,
                        sample_counts,
                        args.mismatch,
                        neighbor_cache.as_ref(),
                    );
                }
            }
        }

        // 计算总覆盖度，包括所有检测到的标签
        let total_genome_cov: f64 = group
            .iter()
            .map(|r| if r.common_tags > 0 { r.eff_cov } else { 0.0 })
            .sum();

        let total_seq_cov: f64 = group
            .iter()
            .map(|r| {
                if r.common_tags > 0 {
                    r.eff_cov * r.total_tags as f64
                } else {
                    0.0
                }
            })
            .sum();

        // 计算每个结果的丰度 - 采用 sylph 的顺序处理方式
        for result in group.iter_mut() {
            // 只要有共享标签就计算丰度
            if result.common_tags > 0 {
                result.taxonomic_abundance = if total_genome_cov > 0.0 {
                    result.eff_cov / total_genome_cov * 100.0
                } else {
                    0.0
                };

                result.sequence_abundance = if total_seq_cov > 0.0 {
                    result.eff_cov * result.total_tags as f64 / total_seq_cov * 100.0
                } else {
                    0.0
                };
            } else {
                result.taxonomic_abundance = 0.0;
                result.sequence_abundance = 0.0;
            }
        }
    }

    // 检查是否提供了taxonomy文件以进行物种级别聚合
    if let Some(taxonomy_file) = &args.taxonomy_file {
        eprintln!("Loading taxonomy information from: {}", taxonomy_file);

        // 读取分类学信息
        let taxonomy_map = read_taxonomy_file(taxonomy_file)?;

        // 聚合到物种级别
        let mut species_results =
            aggregate_to_species_level(&sample_groups, &taxonomy_map, effective_min_ani)?;

        // 获取所有样本ID
        let all_samples: HashSet<String> = sample_groups.keys().cloned().collect();

        // 生成过滤前的物种级别TSV格式丰度矩阵
        let pre_filter_tsv_name = format!("pre_gscore_filter_{}", args.tsv_name);
        eprintln!(
            "Writing pre-filter species abundance matrix: {}",
            pre_filter_tsv_name
        );
        write_species_abundance_matrix(
            &species_results,
            &all_samples,
            args.log_path.clone(),
            &pre_filter_tsv_name,
            &mut writer,
        )?;

        // 应用 G-score 过滤
        eprintln!(
            "Applying G-score filtering with threshold: {:.2}",
            args.gscore_threshold
        );
        species_results = filter_species_by_gscore(&mut species_results, args.gscore_threshold);

        // 生成过滤后的物种级别TSV格式丰度矩阵
        eprintln!(
            "Writing post-filter species abundance matrix: {}",
            args.tsv_name
        );
        write_species_abundance_matrix(
            &species_results,
            &all_samples,
            args.log_path.clone(),
            &args.tsv_name,
            &mut writer,
        )?;

        // 输出物种级别的统计信息
        writeln!(writer, "Species-level Profile Results:")?;
        writeln!(writer, "------------------------------")?;
        writeln!(
            writer,
            "Sample files: {} files processed",
            sample_files.len()
        )?;
        writeln!(writer, "Database file: {}", args.db_file)?;
        writeln!(writer, "Taxonomy file: {}", taxonomy_file)?;
        writeln!(writer, "Total species detected: {}", species_results.len())?;
        writeln!(writer, "\nSpecies composition summary:")?;
        writeln!(
            writer,
            "{:<50} {:<15} {:<15} {:<15} {:<10} {:<10}",
            "Species", "Genomes", "Total_Tags", "Reads_Count", "G-score", "Avg_Abundance"
        )?;
        writeln!(writer, "{:-<120}", "")?;

        for species_result in &species_results {
            let avg_abundance: f64 = species_result.sample_abundances.values().sum::<f64>()
                / species_result.sample_abundances.len() as f64;
            let species_name = if species_result.taxonomy.species.is_empty() {
                format!("{}_sp", species_result.taxonomy.genus)
            } else {
                species_result.taxonomy.species.clone()
            };

            writeln!(
                writer,
                "{:<50} {:<15} {:<15} {:<15} {:<10.2} {:<10.4}",
                species_name,
                species_result.genome_count,
                species_result.total_tags,
                species_result.reads_count,
                species_result.gscore,
                avg_abundance
            )?;
        }
    } else {
        // 原始的基因组级别输出
        // 生成TSV格式的丰度矩阵
        write_abundance_matrix(
            &sample_groups,
            &all_genomes,
            args.log_path.clone(),
            &args.tsv_name,
            &mut writer,
        )?;

        // 将所有结果收集到一个新的向量中
        let mut final_results: Vec<GenomeProfileResult> =
            sample_groups.into_values().flatten().collect();

        // 按基因组ID和ANI值排序
        final_results.sort_by(|a, b| {
            a.sample_id
                .cmp(&b.sample_id)
                .then_with(|| a.genome_id.cmp(&b.genome_id))
                .then_with(|| b.adjusted_ani.total_cmp(&a.adjusted_ani))
        });

        // 输出结果
        writeln!(writer, "Genome-level Profile Results:")?;
        writeln!(writer, "-----------------------------")?;
        writeln!(
            writer,
            "Sample files: {} files processed",
            sample_files.len()
        )?;
        writeln!(writer, "Database file: {}", args.db_file)?;
        writeln!(writer, "\nGenome composition:")?;
        writeln!(
            writer,
            "{:<30} {:<20} {:<10} {:<12} {:<12} {:<12} {:<12} {:<10} {:<10} {:<10} {:<10}",
            "Genome_ID",
            "Sample_ID",
            "ANI(%)",
            "Tax_Abund(%)",
            "Seq_Abund(%)",
            "Common_Tags",
            "Total_Tags",
            "Eff_cov",
            "Breadth",
            "GapCV",
            "MaxGap%"
        )?;
        writeln!(writer, "{:-<140}", "")?;

        // anchor 置信度列的格式化：无位置索引（旧库/sketch 模式）时输出 NA
        let fmt_anchor = |x: Option<f64>, scale: f64| -> String {
            match x {
                Some(v) => format!("{:.3}", v * scale),
                None => "NA".to_string(),
            }
        };

        let mut current_genome = String::new();
        for result in final_results {
            if current_genome != result.genome_id {
                if !current_genome.is_empty() {
                    writeln!(writer)?;
                }
                current_genome = result.genome_id.clone();
            }

            let (breadth, gap_cv, max_gap) = match &result.anchor {
                Some(a) => (
                    fmt_anchor(Some(a.breadth), 1.0),
                    fmt_anchor(a.gap_cv, 1.0),
                    fmt_anchor(Some(a.max_gap_frac), 100.0),
                ),
                None => ("NA".to_string(), "NA".to_string(), "NA".to_string()),
            };
            writeln!(writer, "{:<30} {:<20} {:<10.2} {:<12.2} {:<12.2} {:<12} {:<12} {:<10.3} {:<10} {:<10} {:<10}",
                result.genome_id,
                result.sample_id,  // 使用实际的样本来源
                result.adjusted_ani,
                result.taxonomic_abundance,
                result.sequence_abundance,
                result.common_tags,
                result.total_tags,
                result.eff_cov,
                breadth,
                gap_cv,
                max_gap)?;
        }
    }

    Ok(())
}
