#!/bin/bash
#SBATCH --job-name=dada2_tax_1st
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64GB
#SBATCH -t 12:00:00
#SBATCH -o dada2_tax_1st_%j.out
#SBATCH -e dada2_tax_1st_%j.err

# 1. Activate environment
source ~/.bashrc

CONDA_ENV="${CONDA_ENV:-dada2_16S}"
conda activate "$CONDA_ENV"

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

# 2. Define paths
: "${DADA2_OUTPUT_DIR:?Set DADA2_OUTPUT_DIR to the DADA2 output directory}"
: "${SILVA_TRAINSET:?Set SILVA_TRAINSET to the SILVA training database path}"
: "${SILVA_SPECIES:?Set SILVA_SPECIES to the SILVA species database path}"

export DADA2_OUTPUT_DIR SILVA_TRAINSET SILVA_SPECIES

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_SCRIPT="${R_SCRIPT:-${SCRIPT_DIR}/dada2_taxonomy_1st.R}"

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "R script not found: $R_SCRIPT"
    exit 1
fi

# 3. Run first sequencing taxonomy
echo "Started: $(date)"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Memory: $SLURM_MEM_PER_NODE"

Rscript "$R_SCRIPT"

STATUS=$?

echo "Finished: $(date)"
exit "$STATUS"