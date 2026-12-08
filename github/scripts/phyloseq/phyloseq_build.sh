#!/bin/bash
#SBATCH --job-name=phyloseq_build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128GB
#SBATCH --time=24:00:00
#SBATCH --output=phyloseq_build_%j.out
#SBATCH --error=phyloseq_build_%j.err

set -eo pipefail

source ~/.bashrc

CONDA_ENV="${CONDA_ENV:-phyloseq_16s}"
conda activate "$CONDA_ENV"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

R_SCRIPT="${R_SCRIPT:-${SCRIPT_DIR}/script_R_phyloseq}"

if [ ! -f "$R_SCRIPT" ]; then
    R_SCRIPT="${R_SCRIPT}.R"
fi

if [ ! -f "$R_SCRIPT" ]; then
    echo "ERROR: R script not found: $R_SCRIPT"
    exit 1
fi

cd "$SCRIPT_DIR"

echo "Running R pipeline..."
Rscript "$R_SCRIPT"

echo "============================================================"
echo "Phyloseq pipeline completed successfully."
echo "============================================================"