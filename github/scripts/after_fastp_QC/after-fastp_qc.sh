#!/bin/bash
#SBATCH --job-name=post_trim-check
#SBATCH --output=fastqc_%j.out
#SBATCH --error=fastqc_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G

# Load Conda environment
CONDA_ENV="${CONDA_ENV:-phyloseq_bioinfo}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

# Define input and output paths
INPUT="${INPUT:?ERROR: Define INPUT before running the script.}"
QC="${QC:?ERROR: Define QC before running the script.}"

# Create output directories
mkdir -p "$QC"
mkdir -p "$QC/multiqc"

# Run FastQC
fastqc "$INPUT"/*.fastq.gz --outdir "$QC" --threads "$SLURM_CPUS_PER_TASK"

echo "FastQC done at $(date)"

# Run MultiQC
multiqc "$QC" --force --filename "After_Fastp_Cornell-qc.html" --outdir "$QC/multiqc"

echo "MultiQC done at $(date)"