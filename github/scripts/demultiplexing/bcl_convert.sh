#!/bin/bash
#SBATCH --job-name=bcl_convert
#SBATCH --account=open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=bcl_convert_%j.out
#SBATCH --error=bcl_convert_%j.err

set -euo pipefail

# Define the locally installed Illumina BCL Convert executable.
BCL_CONVERT="${BCL_CONVERT:-bcl-convert}"

# Define the sequencing run directory containing the raw BCL data.
RUN_DIR="${RUN_DIR:?ERROR: Define RUN_DIR before running the script.}"

# Define the sample sheet used for demultiplexing.
SAMPLE_SHEET="${RUN_DIR}/SampleSheet.csv"

# Define the directory that will receive the demultiplexed FASTQ files.
OUTPUT_DIR="${OUTPUT_DIR:?ERROR: Define OUTPUT_DIR before running the script.}"

# Stop the analysis if the output directory already contains files.
if find "$OUTPUT_DIR" -mindepth 1 -print -quit | grep -q .; then
    echo "ERROR: The output directory is not empty: $OUTPUT_DIR"
    exit 1
fi

# Run BCL Convert using the complete run folder and sample sheet.
"$BCL_CONVERT" \
    --bcl-input-directory "$RUN_DIR" \
    --sample-sheet "$SAMPLE_SHEET" \
    --output-directory "$OUTPUT_DIR" \
    --force

