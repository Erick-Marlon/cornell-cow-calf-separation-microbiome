# Cornell 16S rRNA Gene Sequencing and Microbiome Analysis

## Project Overview

This repository contains the scripts and documentation used to process and analyze 16S rRNA gene sequencing data from a collaborative project between Cornell University and Pennsylvania State University.

The workflow covers sequencing data quality control, read preprocessing, DADA2-based amplicon sequence variant (ASV) inference, taxonomic classification, and construction and quality assessment of a combined phyloseq object.

The analysis was performed by Erick Marlon Pereira, with support from Samantha Seibel and under the supervision of Dr. Erika Ganda.

## Project Description

The project investigates the effects of delayed cow-calf separation on the animal microbiome. This repository documents the computational workflow developed to process the 16S rRNA gene sequencing data generated for the project.

The two sequencing runs were processed independently during ASV inference and subsequently combined for downstream data integration and quality assessment.

## Computational Environment

The analyses were performed using the Pennsylvania State University Research Computing and Cyberinfrastructure (Penn State RC) high-performance computing (HPC) system.

| Component | Description |
|---|---|
| Computing system | Penn State RC HPC |
| Operating system | Linux |
| Job scheduler | SLURM |
| Workflow execution | Batch jobs submitted through SLURM |
| Software management | Conda environments and R packages |

The scripts include SLURM directives specifying computational resources such as CPUs, memory, and execution time. User-specific account settings were removed from the portable versions.

Environment names and input/output directories can be configured through environment variables, allowing the scripts to be adapted to other computing systems.

## Analysis Workflow

### 1. Raw Data and Initial Quality Control

Raw sequencing files from two sequencing runs were organized separately. The second sequencing run included the original sequencing output and its demultiplexed data.

Initial quality control was conducted using FastQC and MultiQC to assess sequencing read quality.

### 2. Read Processing with fastp

Sequencing reads were processed using fastp. This stage included read filtering and preprocessing, with logs and reports organized separately.

FastQC and MultiQC were subsequently used to assess read quality after processing.

### 3. DADA2-Based Filtering and Trimming

Reads underwent additional filtering and trimming before ASV inference. Quality control was performed after trimming to evaluate the processed reads.

### 4. ASV Inference with DADA2

The two sequencing runs were processed independently because each run required its own error-rate estimation and denoising workflow. Processing was organized into separate stages to manage computational memory requirements.

The DADA2 workflow included:

- Learning forward and reverse sequencing error rates.
- Denoising forward and reverse reads.
- Merging paired-end reads.
- Constructing ASV abundance tables.
- Removing chimeric sequences.
- Generating read-tracking tables.
- Saving intermediate R objects, error models, sequence tables, tracking results, and diagnostic figures.

### 5. Taxonomic Classification

Taxonomic assignments were generated using SILVA reference databases at the genus and species levels. Taxonomic classification outputs were generated separately for each sequencing run.

### 6. Phyloseq Object Construction

The ASV tables and taxonomic assignments from both sequencing runs were combined to construct a unified phyloseq object. Sample metadata were incorporated from `Metadata_Cornell_Erick.csv`.

The resulting dataset contained **1,071 samples and 131,622 unique ASVs** after combining the two sequencing runs.

Sample matching, missing metadata matches, ProjectID mappings, read depth by ProjectID, ASV sequence mappings, and taxonomy conflicts were documented in separate reports.

The combined phyloseq object was saved as `ps_raw.rds`, alongside the combined ASV and taxonomy tables.

### 7. Phyloseq Quality Control

A dedicated quality-control workflow was used to assess the combined phyloseq object. The outputs include:

- General dataset summary.
- Sequencing read depth per sample and read-depth summary.
- Alpha-diversity metrics, including Observed richness, Shannon, and Simpson indices.
- Taxonomic classification coverage.
- Missing metadata values and missing values by sample.
- ASV abundance distribution.
- Quality-control plots and a text summary report.

These outputs support the assessment of dataset structure, sequencing depth, taxonomic annotation, metadata completeness, and ASV abundance patterns before downstream analyses.

## Repository Organization

The public repository contains portable versions of the analysis scripts, organized by workflow stage.

```text
cornell-cow-calf-separation-microbiome/
└── scripts/
    ├── demultiplexing/
    ├── raw_check/
    ├── fastp/
    ├── after_fastp_QC/
    ├── trimming_dada2/
    ├── after_trimming-QC/
    ├── dada2/
    │   ├── 1st_sequencing/
    │   └── 2nd_sequencing/
    └── phyloseq/
```

The original project workflow uses the following numbered directories for data and analysis outputs:

- `0.0-raw/` — Raw and demultiplexed sequencing data.
- `0.1-qc/` — Initial quality control of raw reads.
- `1.0-fastp/` — Read processing, filtered reads, logs, and reports.
- `1.1-fastp-qc/` — Quality control after fastp.
- `1.2-dada2-trimming/` — Read filtering and trimming.
- `1.3-dada2-trimming-qc/` — Quality control after trimming.
- `2.0-dada2/` — ASV inference, error models, sequence tables, taxonomic assignments, tracking results, and diagnostic figures for each sequencing run.
- `3.0-phyloseq/` — Combined phyloseq object, ASV and taxonomy tables, dataset reports, and quality-control outputs.
- `data/` — Sample metadata and primer/adapter information.
- `ref/` — Reference database resources.

These data and output directories are part of the original analysis workflow and are not included in the public repository.

## Software and Package Versions

The computational workflow uses separate Conda environments for different processing stages.

### 1. Read Quality Control and Preprocessing

**Conda environment:** `qc_trim`

| Tool | Version | Purpose |
|---|---:|---|
| fastp | 0.22.0 | Read quality filtering and preprocessing |
| FastQC | 0.12.1 | Raw and trimmed read quality assessment |
| MultiQC | 1.35 | Aggregation of quality control reports |
| Cutadapt | 2.6 | Primer and adapter trimming |
| Trimmomatic | 0.40 | Read trimming |

**Python:** 3.6.15

### 2. ASV Inference

**Conda environment:** `dada2_16S`

| Package | Version | Purpose |
|---|---:|---|
| R | 4.5.3 | Statistical computing environment |
| DADA2 | 1.38.0 | ASV inference, error modeling, and chimera removal |
| Biostrings | 2.78.0 | DNA sequence manipulation |
| ShortRead | 1.68.0 | High-throughput sequencing data handling |
| BiocParallel | 1.44.0 | Parallel processing |
| ggplot2 | 4.0.3 | Data visualization |

### 3. Data Processing and Phyloseq Object Construction

**Conda environment:** `phyloseq_16s`

| Package | Version | Purpose |
|---|---:|---|
| R | 4.5.3 | Statistical computing environment |
| phyloseq | 1.54.0 | Microbiome data integration and analysis |
| microbiome | 1.32.0 | Microbiome analysis |
| vegan | 2.7-5 | Ecological diversity and community analysis |
| ANCOMBC | 2.12.0 | Differential abundance analysis |
| DESeq2 | 1.50.2 | Differential abundance analysis |
| ape | 5.8-1 | Phylogenetic analysis |
| picante | 1.8.2 | Phylogenetic diversity analysis |
| ggplot2 | 4.0.3 | Data visualization |
| tidyverse | 2.0.0 | Data manipulation and visualization |

## Reproducibility and Execution

The scripts were developed for execution in a Linux HPC environment using SLURM.

Before running the workflow:

1. Install the required software and packages in the corresponding Conda environments.
2. Make the raw sequencing data, metadata, and SILVA reference databases available.
3. Configure the required input and output directory environment variables.
4. Review the SLURM resource specifications in each shell script.
5. Submit the corresponding jobs through SLURM.

SLURM scripts can be submitted using:

```bash
sbatch script_name.sh
```

The portable scripts avoid fixed user-specific directory paths and allow project directories and other settings to be configured through environment variables. Required variables and their expected values should be checked in each script before execution.

Software versions listed above describe the computational environments used in the original analysis. Reproducing the workflow may require installing compatible versions of these tools and packages.

## Data Availability

Raw sequencing data, sample metadata, reference databases, intermediate analysis files, and generated results are not distributed in this repository.

The repository provides the scripts required to reproduce the documented computational workflow, provided that the corresponding input data and reference resources are available.

## Scope of This Repository

This repository documents the computational workflow through the construction and quality assessment of the combined phyloseq dataset. It contains portable analysis scripts and documentation, but does not constitute a report of biological findings or conclusions from downstream statistical analyses.