#!/bin/bash
#SBATCH --job-name=trimmed_qc
#SBATCH --output=trimmed_qc_%j.out
#SBATCH --error=trimmed_qc_%j.err
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64GB

echo "========================================"
echo "Starting FastQC and MultiQC..."
date
echo "========================================"

source "$(conda info --base)/etc/profile.d/conda.sh"

CONDA_ENV="${CONDA_ENV:-phyloseq_bioinfo}"
conda activate "$CONDA_ENV"

: "${INPUT:?Set INPUT to the directory containing the trimmed FASTQ files}"
: "${QC:?Set QC to the output directory for quality control reports}"

mkdir -p "$QC/fastqc"
mkdir -p "$QC/multiqc"

fastqc "$INPUT"/*.fastq.gz \
    --outdir "$QC/fastqc" \
    --threads "$SLURM_CPUS_PER_TASK"

echo "FastQC completed at $(date)"

multiqc "$QC/fastqc" \
    --force \
    --outdir "$QC/multiqc" \
    --filename "Erick_Cornell_post_trim_qc.html"

echo "MultiQC completed at $(date)"

echo "========================================"
echo "Quality assessment finished."
date
echo "========================================"