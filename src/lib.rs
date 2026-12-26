//! <br><br>
//! <p align="center">
//!   <img src="https://raw.githubusercontent.com/rderelle/kamino/main/images/logo_kamino.svg" alt="kamino logo" width="400">
//! </p>
//!
//! <br>
//!
//! - [How it works](#how-it-works)
//! - [When the logic breaks down](#when-the-logic-breaks-down)
//! - [Usage](#usage)
//! - [Input](#input)
//! - [Output](#output)
//! - [Choosing parameters](#choosing-parameters)
//! - [Protein clusters](#protein-clusters-orthogroup-like-units)
//!
//! # How it works
//!
//! kamino builds amino acid alignments from proteome files in an alignment- and
//! reference-free manner. It is very fast and easy to use, since it needs no marker genes,
//! orthogroups or multiple sequence alignments.
//!
//! Like most alignment-free methods, it considers the characters found between two anchors
//! (k-mers) to be homologous. kamino identifies sequences of equal length between anchors
//! shared across samples, named variant groups, and concatenates their pseudoalignments into
//! a final alignment.
//!
//! The main advantage of kamino over other alignment- and reference-free methods is its low
//! memory usage: it does not store the entire k-mer diversity. Instead, it first counts k-mer
//! occurrences across isolates (pass 1), and then extracts only the protein regions that form
//! a valley in these counts, i.e. that contain variants (pass 2). In doing so, kamino's
//! memory usage is dominated by the amount of extracted sequences, which decreases at high
//! divergence.
//!
//! kamino workflow, with parameters in green. Compared to the published version, amino acid
//! recoding is now optional (since v2.3.0) and k-mers are counted exactly rather than
//! estimated (since v2.5.0):
//!
//! <p align="center">
//!   <img src="https://raw.githubusercontent.com/rderelle/kamino/main/images/workflow_kamino.svg" alt="kamino workflow" width="100%">
//! </p>
//!
//! 1. **Pass 1: count.** The occupancy of each k-mer is the number of samples containing it.
//!    A k-mer is *shared* when its occupancy is at least `-f` times the number of samples.
//! 2. **Pass 2: extract.** Along each protein, a shared k-mer followed by a less frequent one
//!    is a left anchor, and a shared k-mer preceded by a less frequent one is a right anchor:
//!    the occupancy drops where a variable region starts and rises where it ends. Each left
//!    anchor is paired with the most frequent right anchor within `-l` amino acids. Sequences
//!    found between the same two anchors form a *variant group*.
//! 3. **Select and deduplicate.** Each variant group is reduced to a single length, and
//!    groups that overlap a better supported one are removed.
//! 4. **Collapse, mask and filter.** Each variant group is reduced to one sequence per
//!    sample, suspicious sequences are masked, and poorly covered columns are removed. The
//!    group is then trimmed to its first and last variable positions, and `-c` positions of
//!    the right anchor are added to provide constant sites.
//! 5. **Concatenate.** The variant groups are ordered by protein cluster and concatenated.
//!
//! # When the logic breaks down
//!
//! The main limitation of this approach, like similar anchor-based algorithms, is that the
//! variant identification depends on the presence of anchors shared across isolates. So the
//! sensitivity of kamino (ie, length of output alignment) decreases with the diversity of the
//! dataset. As shown in the manuscript, kamino remained effective up to the family level in
//! prokaryotes and the phylum level in eukaryotes. On the other side of the diversity
//! spectrum, it is not ideal for within species analyses since intergenic and synonymous
//! variants are missed, although it depends on the question being asked.
//!
//! The method relies on one assumption: *sequences of the same length found between the same
//! two anchors are homologous, position by position*. This assumption can fail in the
//! following situations:
//! - sequences are homologous but not orthologous: this happens when a gene has several
//!   copies and some isolates only have one of them, for example because their proteome is
//!   incomplete. In isolates with several copies, kamino collapses these into a strict
//!   consensus, in which the positions that differ between copies are masked (`X`). If enough
//!   isolates have several copies (more than 15% with the default `-f`), these positions
//!   contain too much missing data and are removed.
//! - sequences of the same length can be misaligned: this happens when a sequence contains
//!   two indels that compensate each other (an insertion and a deletion of the same size).
//!   Its length is unchanged, but the positions between the two indels are shifted.
//!   Micro-inversions have a similar effect. Since shifted positions usually differ from
//!   those of the other isolates, kamino masks (`X`) the whole sequence when it has at least
//!   `-m` consecutive differences (5 by default) from the majority consensus of its variant
//!   group. Shorter misalignments are not detected.
//!
//! The method is therefore not infallible, but the impact of these errors is expected to be
//! limited: variant groups are short and come from a large number of proteins, so each error
//! only affects a small fraction of the alignment.
//!
//! # Usage
//!
//! ```bash
//! # standard analysis of proteomes using 4 CPUs
//! kamino -i <input_dir> -t 4
//!
//! # also get a NJ tree
//! kamino -i <input_dir> -t 4 --nj
//!
//! # use bacterial genome assemblies as input instead
//! kamino -i <input_dir> -t 4 --genomes
//!
//! # get a longer alignment by lowering the minimum sample occupancy per position
//! kamino -i <input_dir> -t 4 -f 0.75
//! ```
//!
//! # Input
//!
//! One or both of the following input sources may be supplied:
//!
//! - **Directory input** (`-i`, `--input-directory`) reads every `.fa`, `.fas`, `.fasta`,
//!   `.faa`, or `.fna` file in a directory. The same extensions followed by `.gz` are also
//!   accepted. A filename without its FASTA and compression extensions becomes the sample
//!   name (for example, `isolate.1.faa.gz` becomes `isolate.1`).
//! - **Table input** (`-I`, `--input-file`) reads a two-column, tab-delimited file without
//!   header, containing `sample_name<TAB>proteome_path` on each line. Relative paths are
//!   resolved from the directory of this file, so it can be moved together with the
//!   proteome files.
//!
//! For **bacterial** isolates, the phylogenomic alignment can also be generated directly 
//! from genome assemblies by selecting the `--genomes` argument, using either `-i` or `-I`. 
//! In this case, an ultra-fast but approximate protein prediction is performed, with 
//! predicted proteomes stored in a temporary directory.
//!
//! # Output
//!
//! `--output` is a filename prefix, not a directory. It can include a directory, which is
//! created if it does not exist (for example, `-o results/run1`). With the default prefix
//! `kamino`, the application writes:
//!
//! - `kamino_alignment.fas` — the concatenated amino-acid alignment;
//! - `kamino_missing.tsv` — the percentage of missing or masked sites per sample;
//! - `kamino_partitions.tsv` — zero-based coordinates, consensus protein names and protein
//!   clusters for the retained variant groups (see below); and
//! - `kamino.log` — what is printed during the run (without the progress bars), after the
//!   command line and followed by the run time or by the error that stopped it.
//!
//! `--nj` additionally writes `kamino_NJ.tree`, a midpoint-rooted neighbor-joining tree in
//! Newick format. It uses F81-corrected distances with LG stationary amino-acid frequencies
//! and is intended as a quick overview, not as a replacement for detailed phylogenetic
//! inference.
//!
//! # Choosing parameters
//!
//! The defaults are suitable for most analyses. The main control on alignment size is
//! `-f`/`--min-freq`: lower values retain sites present in fewer samples, producing a longer
//! alignment with more missing data. Missing residues are written as `-`; ambiguous or masked
//! residues are written as `X`.
//!
//! The other parameters refine how anchors and retained regions are handled:
//!
//! - `-k`/`--k` sets the anchor k-mer size. It can be adjusted for the evolutionary scale of
//!   the dataset; for example, `-k 9` generates longer alignments for within-species analyses
//!   while `-k 7` gives longer alignments at high divergences.
//! - `-c`/`--constant` controls how many constant anchor sites are added to each retained
//!   variant group in the final alignment. It does not affect which variants are identified.
//! - `-l`/`--length-middle` sets the maximum amino-acid length allowed between adjacent
//!   shared anchors. At high divergences, longer alignments can be obtained with values up to
//!   around 100 amino acids.
//! - `-m`/`--mask` sets the minimum run of consecutive amino-acid differences to mask; use
//!   `0` to disable this filtering.
//! - `-r`/`--recode` enables the Dayhoff6, SR6, or KGB6 six-state recoding scheme for anchor
//!   discovery. Output is still written using the original amino-acid alphabet.
//!
//! # Protein clusters (orthogroup-like units)
//!
//! Variant groups are clustered into orthogroup-like units, which can be used for the
//! detection of outliers.
//!
//! Before the alignment is written, the filtered variant groups are clustered according to
//! the proteins they were found in. Two variant groups are considered co-located in a sample
//! when they are found in the same protein set. They are linked when co-located in more than
//! half of the samples in which both are present, and clusters are the connected components
//! of these links. Variant groups of the same cluster are placed next to each other in the
//! alignment, and their cluster is reported in the partition file.
//!
//! This clustering uses a fixed majority threshold (no user-defined parameters) and is
//! deterministic. It is deliberately stringent to avoid chaining: variant groups from
//! different proteins are rarely merged, at the cost of occasionally splitting a protein into
//! several clusters (e.g. variant groups found only in some isoforms).
//!
//! A partition file looks like this (columns are tab-separated):
//!
//! ```text
//! start_pos  end_pos  length  consensus protein name  protein cluster
//! 0          41       42      DNA gyrase subunit A    1
//! 42         59       18      DNA gyrase subunit A    1
//! 60         107      48      DNA gyrase subunit A    1
//! 108        142      35      ribosomal protein L2    2
//! 143        168      26      elongation factor Tu    3
//! 169        175      7       elongation factor Tu    3
//! ```
//!
//! Each line is one variant group (zero-based, inclusive coordinates). The variant groups of
//! a cluster are adjacent, so each cluster occupies one continuous block of the alignment
//! (positions 0 to 107 for cluster 1), and a cluster may contain a single variant group
//! (cluster 2). Clusters are built from protein identifiers, not names, so two clusters can
//! share a name (e.g. the paralogs GroEL1 and GroEL2, both often annotated as 'chaperonin
//! GroEL').
use anyhow::Context;
use clap::Parser;

mod group_clustering;
mod group_extraction;
mod group_filtering;
mod group_sorting;
mod io;
mod kmer_counts;
mod output;
mod phylo;
mod protein_prediction;
mod recode;
mod run_log;

pub use recode::RecodeScheme;

use output::OutputPaths;
use run_log::{say, RunLog};

#[derive(Parser, Debug)]
#[command(name = "kamino", author, version, about)]
#[command(group = clap::ArgGroup::new("input_source").required(true).multiple(true).args(["input", "input_file"]))]
/// Parsed command-line options shared by the binary and integration tests.
pub struct Args {
    /// Directory containing proteome FASTA files.
    #[arg(short, long = "input-directory", help_heading = "Main parameters")]
    pub input: Option<std::path::PathBuf>,

    /// TSV table with `species_name<TAB>path_to_fasta` rows.
    #[arg(short = 'I', long = "input-file", help_heading = "Main parameters")]
    pub input_file: Option<std::path::PathBuf>,

    /// Prefix for output files; its directory is created if needed.
    #[arg(
        short,
        long,
        default_value = "kamino",
        help_heading = "Main parameters"
    )]
    pub output: std::path::PathBuf,

    /// k-mer size [default: 8; 13 when six-state recoding is enabled].
    #[arg(short, long, help_heading = "Main parameters")]
    pub k: Option<usize>,

    /// Optional six-state amino-acid k-mer recoding scheme.
    #[arg(
        short = 'r',
        long = "recode",
        value_enum,
        help_heading = "Main parameters"
    )]
    pub recode: Option<RecodeScheme>,

    /// Minimum fraction of species present per alignment position [f=0.85].
    #[arg(
        short = 'f',
        long = "min-freq",
        default_value_t = 0.85,
        hide_default_value = true,
        help_heading = "Main parameters"
    )]
    pub min_freq: f32,

    /// Constant positions [default: 1; 3 when six-state recoding is enabled].
    #[arg(short, long, help_heading = "Main parameters")]
    pub constant: Option<usize>,

    /// Maximum amino-acid length between two adjacent shared anchors [l=70].
    #[arg(
        short = 'l',
        long = "length-middle",
        default_value_t = 70,
        hide_default_value = true,
        help_heading = "Main parameters"
    )]
    pub length_middle: usize,

    /// Consecutive amino-acid differences required for masking [m=5]; 0 disables.
    #[arg(
        short = 'm',
        long = "mask",
        default_value_t = 5,
        hide_default_value = true,
        help_heading = "Main parameters"
    )]
    pub mask: usize,

    /// Number of threads [t=1].
    #[arg(
        short = 't',
        long,
        default_value_t = 1,
        hide_default_value = true,
        help_heading = "Main parameters"
    )]
    pub threads: usize,

    /// Treat inputs as bacterial genomes and predict proteins first.
    #[arg(long = "genomes", help_heading = "Optional input")]
    pub genomes: bool,

    /// Build a neighbor-joining tree.
    #[arg(long = "nj", help_heading = "Optional output")]
    pub nj: bool,
}

fn print_startup_banner(args: &Args, k: usize, constant: usize, log: &RunLog) {
    let mut parameters = Vec::new();

    if let Some(input) = args.input.as_ref() {
        parameters.push(format!("input-directory={}", input.display()));
    }
    if let Some(input_file) = args.input_file.as_ref() {
        parameters.push(format!("input-file={}", input_file.display()));
    }
    if args.genomes {
        parameters.push("genomes=true".to_string());
    }
    parameters.push(format!("k={k}"));
    parameters.push(format!("min-freq={}", args.min_freq));
    parameters.push(format!("output={}", args.output.display()));
    parameters.push(format!("constant={constant}"));
    parameters.push(format!("length-middle={}", args.length_middle));
    parameters.push(format!("mask={}", args.mask));
    parameters.push(format!("threads={}", args.threads));
    parameters.push(format!(
        "recode={}",
        args.recode
            .map_or_else(|| "none".to_string(), |scheme| scheme.to_string())
    ));
    if args.nj {
        parameters.push("nj=true".to_string());
    }

    say!(log, "kamino {}", env!("CARGO_PKG_VERSION"));
    say!(log, "parameters: {}", parameters.join(" "));
}

/// Validate arguments, collect inputs, run the analysis, and write output files. What
/// is printed is also written to `<prefix>.log`, with the run time or the error that
/// stopped the run. The directory of the output files is created if it does not exist.
pub fn run_with_args(args: Args) -> anyhow::Result<()> {
    let paths = output::output_paths(&args.output);
    if let Some(dir) = args.output.parent() {
        std::fs::create_dir_all(dir)
            .with_context(|| format!("cannot create the output directory {}", dir.display()))?;
    }
    let log = RunLog::create(&paths.log)?;
    let result = run(&args, &paths, &log);
    let closed = log.finish(&result);
    result.and(closed)
}

fn run(args: &Args, paths: &OutputPaths, log: &RunLog) -> anyhow::Result<()> {
    // Defaults and bounds are kept here so tests and the CLI share identical behavior.
    let (alphabet, k, constant) = resolve_alphabet_parameters(args.recode, args.k, args.constant)?;
    print_startup_banner(args, k, constant, log);
    anyhow::ensure!(
        (0.6..=1.0).contains(&args.min_freq),
        "min_freq must be between 0.6 and 1.0"
    );
    anyhow::ensure!(args.threads > 0, "threads must be >=1");
    // Merge the optional input sources into one sorted list of species inputs.
    let mut species_inputs = Vec::new();
    if let Some(t) = args.input_file.as_ref() {
        species_inputs.extend(io::collect_species_inputs_from_table(t)?);
    }
    if let Some(d) = args.input.as_ref() {
        species_inputs.extend(io::collect_species_inputs_from_dir(d)?);
    }
    let output_dir = args
        .output
        .parent()
        .map(std::path::Path::to_path_buf)
        .unwrap_or_else(|| std::path::PathBuf::from("."));

    say!(log, "# process input files");
    // Genome mode creates temporary predicted proteomes next to the output prefix;
    // keeping the TempDir alive until the end guarantees those files remain readable.
    let mut genomes_tmpdir = None;
    if args.genomes {
        say!(log, " . predict proteins from bacterial genomes");
        let tmpdir = tempfile::Builder::new()
            .prefix("tmp_kamino_")
            .rand_bytes(6)
            .tempdir_in(&output_dir)
            .with_context(|| format!("create temporary directory in {}", output_dir.display()))?;
        species_inputs =
            protein_prediction::predict_proteomes(&species_inputs, tmpdir.path(), args.threads)?;
        genomes_tmpdir = Some(tmpdir);
    }
    anyhow::ensure!(
        !species_inputs.is_empty(),
        "At least one input source with files must be provided."
    );
    // The extraction, sorting, and filtering stages return in-memory rows and partition metadata;
    // the output module owns all filesystem side effects after this point.
    let raw_groups = group_extraction::extract_groups(
        &species_inputs,
        k,
        args.min_freq,
        args.length_middle,
        constant,
        alphabet,
        args.threads,
        !args.genomes,
        log,
    )?;
    say!(log, "# analyse variant groups");
    say!(log, " . raw variant groups: {}", raw_groups.groups.len());

    let sorted_groups = group_sorting::sort_and_deduplicate_groups(raw_groups, alphabet)?;
    say!(
        log,
        " . sorted variant groups: {}",
        sorted_groups.raw_candidates.len()
    );

    let res = group_filtering::filter_groups(
        sorted_groups,
        args.min_freq,
        constant,
        args.mask,
        args.threads,
    )?;
    say!(log, " . filtered variant groups: {}", res.partitions.len());
    say!(
        log,
        " . protein clusters: {}",
        res.partition_clusters.last().copied().unwrap_or(0)
    );

    let (alen, amiss, aconstant) = output::write_outputs(
        paths,
        &res.species_names,
        res.concat,
        res.partitions,
        res.partition_names,
        res.partition_clusters,
        args.nj,
        args.threads,
        log,
    )?;

    say!(log, "# output files");
    say!(
        log,
        " . alignment: length={} constant={:.1}% missing={:.1}%",
        alen,
        aconstant,
        amiss
    );
    if args.nj {
        say!(log, " . NJ tree");
    }
    drop(genomes_tmpdir);
    Ok(())
}

fn resolve_alphabet_parameters(
    recode: Option<RecodeScheme>,
    requested_k: Option<usize>,
    requested_constant: Option<usize>,
) -> anyhow::Result<(recode::Alphabet, usize, usize)> {
    let alphabet = recode::Alphabet::new(recode);
    let (default_k, default_constant) = if recode.is_some() { (13, 3) } else { (8, 1) };
    let k = requested_k.unwrap_or(default_k);
    let constant = requested_constant.unwrap_or(default_constant.min(k));
    anyhow::ensure!((1..=alphabet.max_packed_k()).contains(&k), "invalid k");
    anyhow::ensure!(constant <= k, "constant <= k");
    Ok((alphabet, k, constant))
}

#[cfg(test)]
mod argument_tests {
    use super::*;

    #[test]
    fn alphabet_specific_defaults_and_explicit_overrides() {
        let (_, k, c) = resolve_alphabet_parameters(None, None, None).unwrap();
        assert_eq!((k, c), (8, 1));
        let (_, k, c) = resolve_alphabet_parameters(Some(RecodeScheme::SR6), None, None).unwrap();
        assert_eq!((k, c), (13, 3));
        let (_, k, c) = resolve_alphabet_parameters(None, Some(4), Some(2)).unwrap();
        assert_eq!((k, c), (4, 2));
        let (_, k, c) =
            resolve_alphabet_parameters(Some(RecodeScheme::Dayhoff6), Some(2), None).unwrap();
        assert_eq!((k, c), (2, 2));
    }

    #[test]
    fn k_bounds_follow_the_packed_alphabet_width() {
        assert!(resolve_alphabet_parameters(None, Some(12), None).is_ok());
        assert!(resolve_alphabet_parameters(None, Some(13), None).is_err());
        assert!(resolve_alphabet_parameters(Some(RecodeScheme::KGB6), Some(21), None).is_ok());
        assert!(resolve_alphabet_parameters(Some(RecodeScheme::KGB6), Some(22), None).is_err());
        assert!(resolve_alphabet_parameters(None, Some(2), Some(3)).is_err());
    }
}
