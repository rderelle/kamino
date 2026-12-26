//! Output writers for the concatenated alignment, missing-data report, partitions,
//! and optional neighbor-joining tree.
use anyhow::{Context, Result};
use std::ffi::OsStr;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::run_log::{say, RunLog};

/// Paths of the output files, derived from the `-o` prefix.
pub struct OutputPaths {
    /// Concatenated alignment.
    pub alignment: PathBuf,
    /// Missing data per sample.
    pub missing: PathBuf,
    /// Coordinates, protein names and clusters of the variant groups.
    pub partitions: PathBuf,
    /// NJ tree (`--nj`).
    pub tree: PathBuf,
    /// Run log.
    pub log: PathBuf,
}

pub fn output_paths(out_base: &Path) -> OutputPaths {
    // Derive all output filenames from one prefix so `-o results/foo` writes
    // `results/foo_alignment.fas`, `results/foo_missing.tsv`, and so on.
    fn build_path(base: &Path, suffix: &str, ext: &str) -> PathBuf {
        let base_name = base.file_name().unwrap_or_else(|| OsStr::new("output"));
        let mut name = base_name.to_os_string();
        name.push(suffix);
        name.push(".");
        name.push(ext);
        let mut path = base.parent().map(Path::to_path_buf).unwrap_or_default();
        path.push(name);
        path
    }
    OutputPaths {
        alignment: build_path(out_base, "_alignment", "fas"),
        missing: build_path(out_base, "_missing", "tsv"),
        partitions: build_path(out_base, "_partitions", "tsv"),
        tree: build_path(out_base, "_NJ", "tree"),
        log: build_path(out_base, "", "log"),
    }
}

#[allow(clippy::too_many_arguments)]
pub fn write_outputs(
    paths: &OutputPaths,
    species: &[String],
    concat: Vec<Vec<u8>>,
    partitions: Vec<(usize, usize, usize)>,
    partition_names: Vec<String>,
    partition_clusters: Vec<usize>,
    generate_nj: bool,
    threads: usize,
    log: &RunLog,
) -> Result<(usize, f64, f64)> {
    // Calculate overall missingness once before writing the FASTA rows.
    let mut w = BufWriter::new(File::create(&paths.alignment)?);
    let total_len = concat.first().map(|v| v.len()).unwrap_or(0);
    let total_pos = total_len * species.len();
    let total_missing: usize = concat
        .iter()
        .map(|s| s.iter().filter(|&&b| b == b'-' || b == b'X').count())
        .sum();
    let miss = if total_pos == 0 {
        0.0
    } else {
        100.0 * total_missing as f64 / total_pos as f64
    };
    let constant_positions = (0..total_len)
        .filter(|&column| {
            let mut amino_acid = None;
            concat.iter().all(|row| match row[column] {
                b'-' | b'X' => true,
                residue => {
                    amino_acid.is_none_or(|previous| previous == residue) && {
                        amino_acid = Some(residue);
                        true
                    }
                }
            })
        })
        .count();
    let constant = if total_len == 0 {
        0.0
    } else {
        100.0 * constant_positions as f64 / total_len as f64
    };
    // FASTA output is wrapped at 60 characters for broad tool compatibility.
    for (sid, name) in species.iter().enumerate() {
        writeln!(w, ">{}", name)?;
        for ch in concat[sid].chunks(60) {
            w.write_all(ch)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()?;
    // Per-species missingness helps users identify problematic samples.
    let mut tw = BufWriter::new(File::create(&paths.missing)?);
    writeln!(tw, "species\tpct_missing")?;
    for (sid, name) in species.iter().enumerate() {
        let len = concat[sid].len().max(1);
        let m = concat[sid]
            .iter()
            .filter(|&&b| b == b'-' || b == b'X')
            .count();
        writeln!(tw, "{}\t{:.1}", name, 100.0 * m as f64 / len as f64)?;
    }
    tw.flush()?;
    // Partitions use the coordinates returned by the extraction pipeline and keep
    // the chosen consensus protein label and protein cluster next to each block.
    let mut pw = BufWriter::new(
        File::create(&paths.partitions)
            .with_context(|| format!("create {:?}", paths.partitions))?,
    );
    writeln!(
        pw,
        "start_pos\tend_pos\tlength\tconsensus protein name\tprotein cluster"
    )?;
    for (((s, e, l), n), c) in partitions
        .into_iter()
        .zip(partition_names)
        .zip(partition_clusters)
    {
        writeln!(pw, "{}\t{}\t{}\t{}\t{}", s, e, l, n, c)?;
    }
    pw.flush()?;
    if generate_nj {
        say!(log, "# build NJ tree");
        // Tree generation is optional because it adds an O(n²·L) distance pass;
        let tree = crate::phylo::nj_tree_newick(species, &concat, threads)
            .map_err(|e| anyhow::anyhow!(e))?;
        let mut tw = BufWriter::new(File::create(&paths.tree)?);
        writeln!(tw, "{}", tree)?;
        tw.flush()?;
    }
    Ok((total_len, miss, constant))
}
