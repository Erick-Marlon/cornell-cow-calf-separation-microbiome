#!/bin/bash
#SBATCH --job-name=dada2_trim
#SBATCH -A open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=128GB
#SBATCH -t 48:00:00
#SBATCH -o trimming_dada2_%j.out
#SBATCH -e trimming_dada2_%j.err

# Load Conda environment
source ~/.bashrc
CONDA_ENV="${CONDA_ENV:-dada2_16S}"
conda activate "$CONDA_ENV"

# Define R script path
R_SCRIPT="${R_SCRIPT:?ERROR: Define R_SCRIPT before running the script.}"

echo "========================================"
echo "Starting DADA2 filtering and trimming..."
date
echo "========================================"

Rscript "$R_SCRIPT"

echo "========================================"
echo "Filtering and trimming completed."
date
echo "========================================"