use super::*;

pub(super) fn read_taxonomy_file(
    taxonomy_file: &str,
) -> Result<FxHashMap<String, Arc<TaxonomyInfo>>> {
    use std::io::BufRead;

    let file = File::open(taxonomy_file)
        .with_context(|| format!("Failed to open taxonomy file: {}", taxonomy_file))?;
    let reader = BufReader::new(file);

    // 预分配 HashMap 容量以提高性能
    let mut taxonomy_map = FxHashMap::default(); // 使用默认容量
    let mut line_count = 0;

    for line in reader.lines() {
        line_count += 1;
        let line = line.context("Failed to read line from taxonomy file")?;
        let line = line.trim();

        // 跳过标题行和空行
        if line_count == 1 || line.is_empty() || line.starts_with('#') {
            continue;
        }

        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 3 {
            eprintln!(
                "Warning: Invalid line format at line {}: {}",
                line_count, line
            );
            continue;
        }

        let accession = parts[0].trim();
        let gtdb_taxonomy = parts[1].trim();

        // 处理genome ID：去掉前缀 (RS_, GB_, 等)
        let genome_id = accession
            .strip_prefix("RS_")
            .or_else(|| accession.strip_prefix("GB_"))
            .or_else(|| accession.strip_prefix("GS_"))
            .unwrap_or(accession);

        // 解析GTDB分类信息并包装在 Arc 中
        match TaxonomyInfo::from_gtdb_string(gtdb_taxonomy) {
            Ok(taxonomy) => {
                let taxonomy_arc = Arc::new(taxonomy);
                // 添加基本ID（例如：GCF_000006685.1）
                taxonomy_map.insert(genome_id.to_string(), Arc::clone(&taxonomy_arc));

                // 添加带_genomic后缀的ID（例如：GCF_000006685.1_genomic）
                let genomic_id = format!("{}_genomic", genome_id);
                taxonomy_map.insert(genomic_id, taxonomy_arc);
            }
            Err(e) => {
                eprintln!("Warning: Failed to parse taxonomy for {}: {}", genome_id, e);
            }
        }
    }

    eprintln!(
        "Loaded taxonomy information for {} genome variants",
        taxonomy_map.len()
    );
    Ok(taxonomy_map)
}

// 从基因组级别聚合到物种级别
pub(super) fn aggregate_to_species_level(
    sample_groups: &HashMap<String, Vec<GenomeProfileResult>>,
    taxonomy_map: &FxHashMap<String, Arc<TaxonomyInfo>>,
    effective_min_ani: f64,
) -> Result<Vec<SpeciesAbundanceResult>> {
    use std::sync::Mutex;

    let species_map = Arc::new(Mutex::new(
        FxHashMap::<String, SpeciesAbundanceResult>::default(),
    ));

    // 采用 sylph 的分层并行策略进行物种聚合
    let sample_groups_arc = Arc::new(sample_groups);

    // 外层并行：处理样本组
    sample_groups_arc
        .par_iter()
        .for_each(|(sample_id, genome_results)| {
            // 为每个样本组创建局部聚合结果 - 预分配容量
            let mut local_species_map: FxHashMap<String, SpeciesAbundanceResult> =
                FxHashMap::default();

            for genome_result in genome_results {
                // 额外的过滤条件：确保只有高质量的genome参与物种聚合
                if genome_result.adjusted_ani < effective_min_ani || genome_result.common_tags == 0
                {
                    continue;
                }

                // 从genome_id中提取标准化的genome标识符
                let genome_id = extract_genome_id_from_path(&genome_result.genome_id);

                // 查找对应的分类信息：先按逐字 ID 查，再回退到剥离扩展名的旧式 ID
                // （taxonomy 文件的键历史上不带 .fasta 等扩展名）
                let taxonomy_arc = taxonomy_map.get(genome_id).or_else(|| {
                    strip_genome_extension(genome_id)
                        .and_then(|stripped| taxonomy_map.get(stripped))
                });
                if let Some(taxonomy_arc) = taxonomy_arc {
                    let species_key = taxonomy_arc.get_species_key();

                    // 获取或创建物种条目 - 使用 Arc 共享而不是克隆
                    let species_result =
                        local_species_map.entry(species_key).or_insert_with(|| {
                            SpeciesAbundanceResult {
                                taxonomy: Arc::clone(taxonomy_arc),
                                sample_abundances: FxHashMap::default(),
                                total_tags: 0,
                                genome_count: 0,
                                reads_count: 0,
                                gscore: 0.0,
                            }
                        });

                    // 累加样本丰度
                    *species_result
                        .sample_abundances
                        .entry(sample_id.clone())
                        .or_insert(0.0) += genome_result.taxonomic_abundance;

                    // 累加标签数、基因组计数和 reads 数
                    species_result.total_tags += genome_result.total_tags;
                    species_result.genome_count += 1;
                    // 使用 common_tags 作为该基因组在该样本中的 reads 数代理
                    species_result.reads_count += genome_result.common_tags;
                } else {
                    eprintln!(
                        "Warning: No taxonomy information found for genome: {}",
                        genome_id
                    );
                }
            }

            // 将局部结果合并到全局结果中
            let mut global_map = species_map.lock().unwrap();
            for (species_key, local_result) in local_species_map {
                let global_result =
                    global_map
                        .entry(species_key)
                        .or_insert_with(|| SpeciesAbundanceResult {
                            taxonomy: Arc::clone(&local_result.taxonomy),
                            sample_abundances: FxHashMap::default(),
                            total_tags: 0,
                            genome_count: 0,
                            reads_count: 0,
                            gscore: 0.0,
                        });

                // 合并样本丰度
                for (sample_id, abundance) in local_result.sample_abundances {
                    *global_result
                        .sample_abundances
                        .entry(sample_id)
                        .or_insert(0.0) += abundance;
                }

                // 合并标签数、基因组计数和 reads 数
                global_result.total_tags += local_result.total_tags;
                global_result.genome_count += local_result.genome_count;
                global_result.reads_count += local_result.reads_count;
            }
        });

    let species_map = Arc::try_unwrap(species_map).unwrap().into_inner().unwrap();
    let mut results: Vec<SpeciesAbundanceResult> = species_map.into_values().collect();

    // 按分类学层级排序
    results.sort_by(|a, b| {
        a.taxonomy
            .kingdom
            .cmp(&b.taxonomy.kingdom)
            .then_with(|| a.taxonomy.phylum.cmp(&b.taxonomy.phylum))
            .then_with(|| a.taxonomy.class.cmp(&b.taxonomy.class))
            .then_with(|| a.taxonomy.order.cmp(&b.taxonomy.order))
            .then_with(|| a.taxonomy.family.cmp(&b.taxonomy.family))
            .then_with(|| a.taxonomy.genus.cmp(&b.taxonomy.genus))
            .then_with(|| a.taxonomy.species.cmp(&b.taxonomy.species))
    });

    Ok(results)
}

// 从文件路径或genome_id中提取标准化的genome标识符
// 注意：不剥离扩展名，基因组 ID 与输入文件名逐字一致（与 sylph 行为相同），
// 保证下游 ground truth / 评分脚本能直接按文件名 join。
pub(super) fn extract_genome_id_from_path(input: &str) -> &str {
    // 如果输入包含路径分隔符，提取文件名
    if input.contains('/') {
        std::path::Path::new(input)
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(input)
    } else {
        input
    }
}

// 旧式 ID 形式：剥离已知基因组文件扩展名（.fasta/.fa/.fna 及其 .gz 变体）。
// 仅用于 taxonomy 查询的兼容回退（taxonomy 文件的键历史上不带扩展名）。
pub(super) fn strip_genome_extension(id: &str) -> Option<&str> {
    id.strip_suffix(".fasta.gz")
        .or_else(|| id.strip_suffix(".fasta"))
        .or_else(|| id.strip_suffix(".fa.gz"))
        .or_else(|| id.strip_suffix(".fa"))
        .or_else(|| id.strip_suffix(".fna.gz"))
        .or_else(|| id.strip_suffix(".fna"))
}

// 读取样本文件列表
pub(super) fn read_sample_list(list_file: &str) -> Result<Vec<String>> {
    let content = std::fs::read_to_string(list_file)?;
    // 预分配 Vec 容量并减少字符串克隆
    let lines: Vec<String> = content
        .lines()
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.to_string())
        .collect();
    Ok(lines)
}

// 从缓存的数据库条目中构建基因组映射关系
pub(super) fn build_genome_mapping_from_cache(
    cached_db_entries: &[SyldbEntry],
) -> FxHashMap<String, (String, String)> {
    // 预分配 HashMap 容量以提高性能
    let mut genome_map = FxHashMap::default();

    // 并行处理数据库条目生成映射
    for entry in cached_db_entries {
        // 获取原始基因组文件路径
        let genome_source = entry.genome_source.clone();
        let genome_id = if let Some(file_name) = std::path::Path::new(&genome_source)
            .file_name()
            .and_then(|s| s.to_str())
        {
            // 基因组 ID 与输入文件名逐字一致（不剥离扩展名）
            file_name.to_string()
        } else {
            genome_source.clone()
        };

        // 返回(序列ID, (基因组ID, 基因组源文件))
        genome_map.insert(entry.sequence_id.clone(), (genome_id, genome_source));
    }

    genome_map
}

// 更新profile函数
