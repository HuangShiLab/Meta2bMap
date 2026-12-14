use anyhow::{Context, Result};
use fxhash::FxHashMap;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

use super::{GenomeProfileResult, QueryResult, SpeciesAbundanceResult, TaxonomyInfo};

struct MultiWriter {
    writers: Vec<Box<dyn Write + Send>>,
}

impl MultiWriter {
    fn new() -> Self {
        MultiWriter {
            writers: Vec::new(),
        }
    }
    fn add_writer(&mut self, writer: Box<dyn Write + Send>) {
        self.writers.push(writer);
    }
}

impl Write for MultiWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        for w in &mut self.writers {
            w.write_all(buf)?;
        }
        Ok(buf.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        for w in &mut self.writers {
            w.flush()?;
        }
        Ok(())
    }
}

pub(super) fn create_multi_writer(out_file_name: &Option<String>) -> Result<Box<dyn Write + Send>> {
    let mut mw = MultiWriter::new();
    mw.add_writer(Box::new(BufWriter::new(std::io::stdout())));
    if let Some(path) = out_file_name {
        let file = File::create(path)
            .with_context(|| format!("Failed to create output file: {}", path))?;
        mw.add_writer(Box::new(BufWriter::new(file)));
    }
    Ok(Box::new(mw))
}

pub(super) fn print_header(writer: &Arc<Mutex<Box<dyn Write + Send>>>) -> Result<()> {
    let mut writer = writer.lock().unwrap();
    writeln!(
        writer,
        "{:<20} {:<20} {:<10} {:<10} {:<15} {:<15} {:<10} {:<10} {:<10} {:<15} {:<10} {:<10}",
        "Sample_file",
        "Genome_file",
        "ANI(%)",
        "Eff_cov",
        "ANI_5-95%",
        "Eff_lambda",
        "Lambda_5-95%",
        "Median_cov",
        "Mean_cov",
        "Containment",
        "Naive_ANI",
        "Contig_name"
    )?;
    writeln!(writer, "{:-<150}", "")?;
    Ok(())
}

pub(super) fn print_result(
    result: &QueryResult,
    writer: &Arc<Mutex<Box<dyn Write + Send>>>,
) -> Result<()> {
    let mut writer = writer.lock().unwrap();
    writeln!(writer, "{:<20} {:<20} {:<10.2} {:<10.3} {:<7.2}-{:<7.2} {:<10.3} {:<7.2}-{:<7.2} {:<10.3} {:<10.3} {:<7} {:<10.2} {:<10}",
        result.sample_file,
        result.genome_file,
        result.adjusted_ani,
        result.eff_cov,
        result.ani_percentile.0,
        result.ani_percentile.1,
        result.eff_lambda,
        result.lambda_percentile.0,
        result.lambda_percentile.1,
        result.median_cov,
        result.mean_cov_geq1,
        result.containment_ind,
        result.naive_ani,
        result.contig_name
    )?;
    Ok(())
}

// 生成TSV格式的丰度矩阵
pub(super) fn write_abundance_matrix(
    sample_groups: &HashMap<String, Vec<GenomeProfileResult>>,
    all_genomes: &HashSet<String>,
    log_path: Option<String>,
    tsv_name: &str,
    writer: &mut Box<dyn Write + Send>,
) -> Result<()> {
    // 如果指定了log_path，使用它，否则使用当前目录
    let output_dir = if let Some(path) = log_path {
        PathBuf::from(path)
    } else {
        std::env::current_dir()?
    };

    // 确保目录存在
    std::fs::create_dir_all(&output_dir)?;

    // 构建TSV文件路径
    let tsv_path = output_dir.join(tsv_name);
    let mut tsv_writer = BufWriter::new(File::create(tsv_path)?);

    // 获取所有样本ID并排序
    let mut sample_ids: Vec<_> = sample_groups.keys().collect();
    sample_ids.sort();

    // 写入表头
    write!(tsv_writer, "Genome")?;
    write!(writer, "\nAbundance Matrix:\n")?;
    write!(writer, "Genome")?;
    for sample_id in &sample_ids {
        write!(tsv_writer, "\t{}", sample_id)?;
        write!(writer, "\t{}", sample_id)?;
    }
    writeln!(tsv_writer)?;
    writeln!(writer)?;

    // 预建每个样本的 genome_id -> abundance 索引，将 O(G*S*R) 线性查找降为 O(G*S)。
    // 同一基因组在同一样本中出现多次时与原 `iter().find()` 语义一致：取第一条。
    let sample_index: FxHashMap<&str, FxHashMap<&str, f64>> = sample_ids
        .iter()
        .map(|sample_id| {
            let mut idx: FxHashMap<&str, f64> = FxHashMap::default();
            if let Some(results) = sample_groups.get(sample_id.as_str()) {
                for r in results {
                    idx.entry(r.genome_id.as_str())
                        .or_insert(r.taxonomic_abundance);
                }
            }
            (sample_id.as_str(), idx)
        })
        .collect();

    // 采用 sylph 的高效并行数据收集策略
    let genome_data: Vec<(String, Vec<f64>)> = all_genomes
        .par_iter()
        .map(|genome_id| {
            let abundances: Vec<f64> = sample_ids
                .iter()
                .map(|sample_id| {
                    sample_index
                        .get(sample_id.as_str())
                        .and_then(|idx| idx.get(genome_id.as_str()))
                        .copied()
                        .unwrap_or(0.0)
                })
                .collect();
            (genome_id.clone(), abundances)
        })
        .collect();

    // 写入每个基因组的丰度数据
    for (genome_id, abundances) in genome_data {
        write!(tsv_writer, "{}", genome_id)?;
        write!(writer, "{}", genome_id)?;
        for abundance in abundances {
            write!(tsv_writer, "\t{:.4}", abundance)?;
            write!(writer, "\t{:.4}", abundance)?;
        }
        writeln!(tsv_writer)?;
        writeln!(writer)?;
    }
    writeln!(writer)?;

    Ok(())
}

// 生成物种级别的TSV格式丰度矩阵
pub(super) fn write_species_abundance_matrix(
    species_results: &[SpeciesAbundanceResult],
    all_samples: &HashSet<String>,
    log_path: Option<String>,
    tsv_name: &str,
    writer: &mut Box<dyn Write + Send>,
) -> Result<()> {
    // 如果指定了log_path，使用它，否则使用当前目录
    let output_dir = if let Some(path) = log_path {
        PathBuf::from(path)
    } else {
        std::env::current_dir()?
    };

    // 确保目录存在
    std::fs::create_dir_all(&output_dir)?;

    // 构建TSV文件路径
    let tsv_path = output_dir.join(tsv_name);
    let mut tsv_writer = BufWriter::new(File::create(tsv_path)?);

    // 获取所有样本ID并排序
    let mut sample_ids: Vec<_> = all_samples.iter().collect();
    sample_ids.sort();

    // 写入表头 (参考Abundance_Stat.all.xls格式)
    write!(
        tsv_writer,
        "#Kingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies"
    )?;
    write!(writer, "\nSpecies-level Abundance Matrix:\n")?;
    write!(
        writer,
        "#Kingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies"
    )?;
    for sample_id in &sample_ids {
        write!(tsv_writer, "\t{}", sample_id)?;
        write!(writer, "\t{}", sample_id)?;
    }
    writeln!(tsv_writer)?;
    writeln!(writer)?;

    // 采用 sylph 的高效并行数据收集策略
    let species_data: Vec<(Arc<TaxonomyInfo>, Vec<f64>)> = species_results
        .par_iter()
        .map(|species_result| {
            let abundances: Vec<f64> = sample_ids
                .iter()
                .map(|sample_id| {
                    species_result
                        .sample_abundances
                        .get(sample_id.as_str())
                        .copied()
                        .unwrap_or(0.0)
                })
                .collect();
            (Arc::clone(&species_result.taxonomy), abundances)
        })
        .collect();

    // 写入每个物种的丰度数据
    for (taxonomy_arc, abundances) in species_data {
        // 写入分类学信息（7列）
        write!(
            tsv_writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            taxonomy_arc.kingdom,
            taxonomy_arc.phylum,
            taxonomy_arc.class,
            taxonomy_arc.order,
            taxonomy_arc.family,
            taxonomy_arc.genus,
            taxonomy_arc.species
        )?;
        write!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            taxonomy_arc.kingdom,
            taxonomy_arc.phylum,
            taxonomy_arc.class,
            taxonomy_arc.order,
            taxonomy_arc.family,
            taxonomy_arc.genus,
            taxonomy_arc.species
        )?;

        // 写入各个样本的丰度值
        for abundance in abundances {
            write!(tsv_writer, "\t{:.6}", abundance)?;
            write!(writer, "\t{:.6}", abundance)?;
        }
        writeln!(tsv_writer)?;
        writeln!(writer)?;
    }
    writeln!(writer)?;

    Ok(())
}
