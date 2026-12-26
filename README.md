[![Cargo Build & Test](https://github.com/rderelle/kamino/actions/workflows/ci.yml/badge.svg)](https://github.com/rderelle/kamino/actions/workflows/ci.yml)
[![Clippy check](https://github.com/rderelle/kamino/actions/workflows/clippy.yml/badge.svg)](https://github.com/rderelle/kamino/actions/workflows/clippy.yml)
[![codecov](https://codecov.io/github/rderelle/kamino/graph/badge.svg?token=6B8WIGZL2F)](https://codecov.io/github/rderelle/kamino)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://bioconda.github.io/recipes/kamino/README.html)

<br><br>
<p align="center">
  <img src="https://raw.githubusercontent.com/rderelle/kamino/main/images/logo_kamino.svg" alt="kamino logo" width="400">
</p>

<br><br>

Builds an amino acid alignment in a reference-free, alignment-free manner from a set of proteomes. Not ‘better’ than traditional marker-based pipelines, but simpler and much faster to run. Typical usages range from between-strains to within-family (prokaryotes) or within-phylum (eukaryotes) phylogenetic analyses.


## Installation
```bash
conda install bioconda::kamino
```

or from source:

```bash
git clone https://github.com/rderelle/kamino.git
cd kamino
cargo build --release           # binary: target/release/kamino
```

## Usage
```bash
# standard analysis of proteomes using 4 CPUs
kamino -i <input_dir> -t 4

# also get a NJ tree
kamino -i <input_dir> -t 4 --nj

# use bacterial genome assemblies as input instead
kamino -i <input_dir> -t 4 --genomes

# get a longer alignment by lowering the minimum sample occupancy per position
kamino -i <input_dir> -t 4 -f 0.75
```

### input
Input consists of proteome files in FASTA format (gzipped or not), with one file per sample. Files can be placed in a single directory, specified with the `-i` argument. Files are then recognised by their extension (.fa, .fas, .fasta, .faa, .fna; gzipped or not) and filenames minus extensions become isolate names in the final alignment. 

Alternatively, the path of input files can be provided in a headerless tab-delimited file using the `-I` argument. This is useful when file names do not encode the sample name or when proteomes are located in multiple directories. The first column of the tab-delimited file should contain the isolate names in the final alignment and the second column the path of proteome files.
```bash
species_soil    new_assemblies/proteins.fas.gz
ncbi_species_1    ncbi/GCA_00076868/proteome.fa.gz
ncbi_species_2    ncbi/GCA_01092864/proteome.fa.gz
```
For **bacterial** isolates, the phylogenomic alignment can also be generated directly from genome assemblies by selecting the `--genomes` argument, using either `-i` or `-I`. In this case, an ultra-fast but approximate protein prediction is performed, with predicted proteomes stored in a temporary directory.

### output
kamino outputs a FASTA amino acid alignment, a file containing the percentage of missing data per isolate, a file containing variant group coordinates in the FASTA alignment, with their consensus protein names and orthogroup-like clusters, and a log file. By default, these output files use the prefix 'kamino', but this can be changed with the `-o` argument.

Additionally, a midpoint-rooted Neighbour-joining tree can be generated together with other output files by selecting the `--nj` optional argument.

## Documentation
More information is available in the [documentation](https://docs.rs/kamino-cli/latest/kamino_cli/). The algorithm is also described in the manuscript mentioned below. Please note that, as of v2.3.0, kamino uses plain amino acids by default rather than recoding them into a 6-letter scheme.

## Citation
> Romain Derelle, John A. Lees and Leonid Chindelevitch. 2026.
> kamino: fast proteome-wide variant calling for amino acid phylogenomics.
> [Molecular Biology and Evolution](https://academic.oup.com/mbe/article/43/10/msag250/8840831)

---
This codebase is provided under the MIT License. Some parts of the code were drafted using AI assistance.
