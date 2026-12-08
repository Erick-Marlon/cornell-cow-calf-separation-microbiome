#!/bin/bash
#SBATCH --job-name=dada2_tax_2nd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -o dada2_tax_2nd_%j.out
#SBATCH -e dada2_tax_2nd_%j.err

# 1. Activate environment
source ~/.bashrc

CONDA_ENV="${CONDA_ENV:-dada2_16S}"
conda activate "$CONDA_ENV"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# 2. Configure output directory and SILVA reference files
if [[ -z "$DADA2_OUTPUT_DIR" || -z "$SILVA_TRAINSET" || -z "$SILVA_SPECIES" ]]; then
    echo "Error: Set DADA2_OUTPUT_DIR, SILVA_TRAINSET and SILVA_SPECIES."
    exit 1
fi

export DADA2_OUTPUT_DIR
export SILVA_TRAINSET
export SILVA_SPECIES

# 3. Configure R script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_SCRIPT="${R_SCRIPT:-${SCRIPT_DIR}/dada2_taxonomy_2nd.R}"

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "Error: R script not found: $R_SCRIPT"
    exit 1
fi

# 4. Run second sequencing taxonomy
echo "Started: $(date)"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Memory: $SLURM_MEM_PER_NODE"

Rscript "$R_SCRIPT"

STATUS=$?

echo "Finished: $(date)"
exit $STATUS