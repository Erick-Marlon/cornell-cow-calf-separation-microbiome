#!/bin/bash
#SBATCH --job-name=cornell_fastqc
#SBATCH --output=fastqc_%j.out
#SBATCH --error=fastqc_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G

# Paths
RAW1="${RAW1:?ERROR: Define RAW1 before running the script.}"
RAW2="${RAW2:?ERROR: Define RAW2 before running the script.}"
QC="${QC:?ERROR: Define QC before running the script.}"

# Create output directory
mkdir -p "$QC"

# Load Conda
CONDA_ENV="${CONDA_ENV:-phyloseq_bioinfo}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

# Run FastQC
fastqc \
    "$RAW1"/*.gz \
    "$RAW2"/*.gz \
    --outdir "$QC" \
    --threads "$SLURM_CPUS_PER_TASK"

echo "FastQC completed at $(date)"

# Run MultiQC
multiqc \
    "$QC" \
    --force \
    --filename "Cornell_raw-qc.html" \
    --outdir "$QC"

echo "MultiQC completed at $(date)"

