#!/bin/bash
#SBATCH --job-name=cornell_fastp
#SBATCH --output=fastp_%j.out
#SBATCH --error=fastp_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G

# Load Conda environment
CONDA_ENV="${CONDA_ENV:-qc_trim}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

# Define input and output paths
RAW_DIR_1="${RAW_DIR_1:?ERROR: Define RAW_DIR_1 before running the script.}"
RAW_DIR_2="${RAW_DIR_2:?ERROR: Define RAW_DIR_2 before running the script.}"

OUT_DIR="${OUT_DIR:?ERROR: Define OUT_DIR before running the script.}"
PRIMER_DIR="$OUT_DIR/cutadapt"
PRIMER_REPORT_DIR="$PRIMER_DIR/logs"
REPORT_DIR="$OUT_DIR/reports"

THREADS="$SLURM_CPUS_PER_TASK"

# Create output directories
mkdir -p "$OUT_DIR"
mkdir -p "$PRIMER_DIR"
mkdir -p "$PRIMER_REPORT_DIR"
mkdir -p "$REPORT_DIR"

# Define 16S V4 primer sequences
FWD_PRIMER="GTGYCAGCMGCCGCGGTAA"
REV_PRIMER="GGACTACNVGGGTWTCTAAT"

# Define Nextera adapter sequence
NEXTERA_ADAPTER="CTGTCTCTTATACACATCT"

# Process each sample
process_sample() {

    R1="$1"
    R2="$2"
    SAMPLE="$3"

    echo "======================================================"
    echo "$(date) Processing sample: $SAMPLE"

    # Remove PCR primers using Cutadapt
    PRIMER_R1="$PRIMER_DIR/${SAMPLE}_R1_noprimer.fastq.gz"
    PRIMER_R2="$PRIMER_DIR/${SAMPLE}_R2_noprimer.fastq.gz"

    cutadapt \
        -g "$FWD_PRIMER" \
        -G "$REV_PRIMER" \
        -e 0.1 \
        --minimum-length 50 \
        --cores "$THREADS" \
        -o "$PRIMER_R1" \
        -p "$PRIMER_R2" \
        "$R1" "$R2" \
        > "$PRIMER_REPORT_DIR/${SAMPLE}.log" 2>&1

    if [ $? -ne 0 ]; then
        echo "$(date) ERROR: cutadapt failed for $SAMPLE"
        return 1
    fi

    # Remove Nextera adapters and polyG artifacts using fastp
    fastp \
        --in1 "$PRIMER_R1" \
        --in2 "$PRIMER_R2" \
        --out1 "$OUT_DIR/${SAMPLE}_R1_trimmed.fastq.gz" \
        --out2 "$OUT_DIR/${SAMPLE}_R2_trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --adapter_sequence "$NEXTERA_ADAPTER" \
        --adapter_sequence_r2 "$NEXTERA_ADAPTER" \
        --trim_poly_g \
        --poly_g_min_len 5 \
        --length_required 50 \
        --thread "$THREADS" \
        --html "$REPORT_DIR/${SAMPLE}_fastp.html" \
        --json "$REPORT_DIR/${SAMPLE}_fastp.json"

    if [ $? -ne 0 ]; then
        echo "$(date) ERROR: fastp failed for $SAMPLE"
        return 1
    fi

    echo "$(date) Finished sample: $SAMPLE"
}

# Process both sequencing runs
for RAW_DIR in "$RAW_DIR_1" "$RAW_DIR_2"; do

    echo "======================================================"
    echo "$(date) Processing directory: $RAW_DIR"

    for R1 in "$RAW_DIR"/*_R1_001.fastq.gz; do

        if [ ! -f "$R1" ]; then
            continue
        fi

        R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}"
        SAMPLE=$(basename "$R1" | sed 's/_R1_001.fastq.gz//')

        if [ ! -f "$R2" ]; then
            echo "$(date) WARNING: Missing R2 for $SAMPLE"
            continue
        fi

        process_sample "$R1" "$R2" "$SAMPLE"

    done

done

# Report pipeline completion
echo "======================================================"
echo "$(date) Pipeline completed."
echo "Output directory: $OUT_DIR"