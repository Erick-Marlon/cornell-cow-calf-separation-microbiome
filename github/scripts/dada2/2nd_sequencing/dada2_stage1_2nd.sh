#!/bin/bash
#SBATCH --job-name=dada2_stage1_2nd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128GB
#SBATCH -t 48:00:00
#SBATCH -o dada2_stage1_2nd_%j.out
#SBATCH -e dada2_stage1_2nd_%j.err

# 1. Activate environment
source ~/.bashrc

CONDA_ENV="${CONDA_ENV:-dada2_16S}"
conda activate "$CONDA_ENV"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# 2. Configure input and output directories
if [[ -z "$DADA2_INPUT_DIR" || -z "$DADA2_OUTPUT_DIR" ]]; then
    echo "Error: Set DADA2_INPUT_DIR and DADA2_OUTPUT_DIR."
    exit 1
fi

export DADA2_INPUT_DIR
export DADA2_OUTPUT_DIR

# 3. Configure R script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_SCRIPT="${R_SCRIPT:-${SCRIPT_DIR}/dada2_stage1_2nd.R}"

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "Error: R script not found: $R_SCRIPT"
    exit 1
fi

# 4. Run second sequencing pipeline
echo "Started: $(date)"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Memory: $SLURM_MEM_PER_NODE"

Rscript "$R_SCRIPT"

STATUS=$?

echo "Finished: $(date)"
exit $STATUS