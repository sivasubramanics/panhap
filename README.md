[![GitHub Release](https://img.shields.io/github/v/release/sivasubramanics/panhap)](https://github.com/sivasubramanics/panhap/releases)
[![GitHub Downloads](https://img.shields.io/github/downloads/sivasubramanics/panhap/total)](https://github.com/sivasubramanics/panhap/releases)

# PanHAP

**PanHAP: A pangenome-informed genome-to-phenome framework for trait mapping and prediction in crop plants.**

PanHAP constructs a nonredundant haplotype block catalog from pangenome assemblies and enables scalable, alignment-free, reference-bias-free genotyping of pangenome-derived haplotypes across large populations.

## Table of Contents

- [Overview](#overview)
- [Installation](#installation)
- [Input files](#input-files)
- [Usage](#usage)
- [Output](#output)
- [Limitations](#limitations)
- [AI Assistance](#ai-assistance)
- [License](#license)
- [Contact](#contact)

## Overview

PanHAP is a Python package that wraps a [Snakemake](https://snakemake.readthedocs.io/) workflow behind a single command, `panhap`. The workflow has four stages:

1. **Single-copy regions:** mask repeated k-mers in each genome and extract single-copy regions.
2. **Clustering:** cluster single-copy regions across genomes with MMseqs2 and pick representatives.
3. **Genotyping:** count k-mers in each sample's reads, then normalize and export genotype tables.

## Installation

PanHAP supports **Linux**. It needs Python >= 3.9, Snakemake >= 9, and one of two ways of providing the bioinformatics tools (samtools, MMseqs2, and R):

- **Conda/Mamba/Micromamba**: each rule creates its own environment.

conda is not pip-installable, so install conda separately ([Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) instructions).

```bash
# Create and activate a dedicated environment
micromamba create -n panhap -c conda-forge -c bioconda python=3.11 pip 
micromamba activate panhap

# Install PanG2P [recommended]
pip install https://github.com/sivasubramanics/panhap/releases/download/v0.1.0/panhap-0.1.0-py3-none-linux_x86_64.whl

panhap --version
```
`conda` or `mamba` can be used instead of `micromamba` in the commands above. If using `micromamba`, make sure to install `conda` in the environment, as Snakemake uses it to create environments for each rule.

## Input files

PanHAP takes two CSV files, each with a header row.

**Genomes** (`-g`): one row per assembly.

```csv
id,path
genomeA,/data/genomes/genomeA.fa
genomeB,/data/genomes/genomeB.fa
```

**Samples** (`-s`): one row per sequenced sample. `path` is either a single `.fq.gz`/`.fastq.gz` file or a directory containing such files (searched recursively).

```csv
id,path
sampleA,/data/reads/sampleA.fq.gz
sampleB,/data/reads/sampleB_dir/
```

Notes:

- **IMPORTANT** - The genomes should have same number and order of sequences (chromsomes)
- Relative paths are resolved against the folder containing the CSV, not the working directory.
- IDs must be unique. Use only letters, digits, `_` and `-` in genome IDs, because they become Snakemake wildcards.
- The CSVs are validated before anything runs, and copies with absolute paths are written to `<outdir>/inputs/`.

## Usage

1. Build the reference Pan-Kmers from genomes:

```bash
panhap build-ref -g genomes.csv -t 32 -m 200 -b outdir
```

Use `--noconda` to use the system's PATH instead of conda environments.

Dry run to validate the workflow without executing any jobs:

```bash
panhap build-ref -g genomes.csv -t 32 -m 200g -b outdir --dryrun
```

### Command-line options

| Option            | Description                                                                                   |
|-------------------|-----------------------------------------------------------------------------------------------|
| `--genomes`, `-g` | Path to input file with genomes FASTA file in id,path format. Header line is must. [required] |
| `--basedir`, `-b` | Base directory path for the project. [default: panhap_out]                                   |
| `--kmer-size`, `-k` | K-mer size for single copy extraction. [default: 31]                                                        |
| `--threads`, `-t` | Number of threads to use. [default: 4]                                                        |
| `--memory`, `-m`  | Memory allocation limit in GB. [default: 16]                                                |
| `--min-len`,      | Minimum length for single copy sequences. [default: 100]                                                        |
| `--max-gap`   | Maximum gap length for single copy sequences. [default: 50]                                                        |
| `--strict`         | Enable strict mode for single copy sequence extraction.                                      |
|`--min-seq-id` | Minimum sequence identity for clustering. [default: 0.90]                                      |
| `--min-cov` | Minimum coverage for clustering. [default: 0.90]                                      |
| `--cov-mode` | Coverage mode for clustering. [default: 1]                                      |
| `--noconda`       | Disable conda environment creation and use system environment.                               |
| `--slurm`         | Submit jobs to Slurm using --threads and --memory per job.                                           |
| `--slurm-jobs` | Maximum concurrent Slurm jobs when --slurm is enabled. [default: 100]                                           |
| `--slurm-time` | Time limit for Slurm jobs in minutes. [default: 120]                                           |
| `--slurm-account` | Slurm account name for job submission.                                           |
| `--dryrun`        | Perform a dry run of the workflow without executing commands.                                |
| `--force`         | Overwrite existing output directory.                                                         |

```bash
panhap build-ref --genomes genomes.csv --basedir results --threads 32 --memory 200g --noconda
```

2. Genotype samples against the reference Singlecopy regions:

```bash
panhap genotype --basedir results --samples samples.csv --threads 32 --memory 200g --noconda
```

## Output

Everything is written below the output directory:

```
panhap_out/
├── 00.buildref/ # Build reference processing and output directories
├── 01.genotype/ # Genotyping processing and output directories
├── genotype_run.yaml # Snakemake run configuration for genotype run
├── benchmarks/ # Benchmark stats of each rule
├── buildref.yaml # Snakemake run configuration for build-ref run
├── genomes.csv # Copy of input genomes CSV with absolute paths
├── logs/ # Logs of each rule
└── samples.csv # Copy of input samples CSV with absolute paths
```

The final output of the workflow is a set of genotype tables in `<outdir>/01.genotype/<label>/03.cohort/`


## Limitations

- **Resource allocation:** the workflow assigns most available resources to BBTools steps. Set `max_mem` and `threads` conservatively to avoid contention, especially on shared systems.
- **Conda environment file counts (`.snakemake/`):** using `--use-conda` creates separate Conda environments per rule and can generate many thousands of small files under `.snakemake/`. On shared filesystems or HPC clusters with strict inode or small-file quotas, prefer `--use-container` or place your work/conda cache on a filesystem with generous inode limits.
- **Per-job parallelism:** every multithreaded rule requests the full `threads` value, so jobs generally run one after another on a single node.
- **Intermediate files:** the workflow does not clean up intermediate files on completion. Large runs can use a lot of disk space, and manual cleanup may be needed.


## AI Assistance

AI tools, including GitHub Copilot, were used to assist with code completion, refactoring, and documentation. All AI-generated content was reviewed by the authors.

## License

Licensed under the GPL-3.0 License.

## Contact

For bugs and feature requests, please [open an issue](https://github.com/sivasubramanics/panhap/issues) on GitHub.

For questions or feedback, reach out to:

- [muru.jayakodi@ag.tamu.edu](mailto:muru.jayakodi@ag.tamu.edu)
- [c.s.sivasubramani@gmail.com](mailto:c.s.sivasubramani@gmail.com)
