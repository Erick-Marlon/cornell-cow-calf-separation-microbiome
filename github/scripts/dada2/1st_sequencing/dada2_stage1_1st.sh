#!/bin/bash
#SBATCH --job-name=dada2_stage1_1st
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128GB
#SBATCH -t 48:00:00
#SBATCH -o dada2_stage1_1st_%j.out
#SBATCH -e dada2_stage1_1st_%j.err

# 1. Activate environment
source ~/.bashrc

CONDA_ENV="${CONDA_ENV:-dada2_16S}"
conda activate "$CONDA_ENV"

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

# 2. Define paths
: "${DADA2_INPUT_DIR:?Set DADA2_INPUT_DIR to the input directory}"
: "${DADA2_OUTPUT_DIR:?Set DADA2_OUTPUT_DIR to the output directory}"

export DADA2_INPUT_DIR DADA2_OUTPUT_DIR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_SCRIPT="${R_SCRIPT:-${SCRIPT_DIR}/dada2_stage1_1st.R}"

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "R script not found: $R_SCRIPT"
    exit 1
fi

# 3. Run first sequencing pipeline
echo "Started: $(date)"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Memory: $SLURM_MEM_PER_NODE"

Rscript "$R_SCRIPT"

STATUS=$?

echo "Finished: $(date)"
exit "$STATUS"