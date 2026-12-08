library(dada2)

# Define input and output paths
fastp_path <- Sys.getenv("FASTP_PATH")
trim_path <- Sys.getenv("TRIM_DIR")

if (!nzchar(fastp_path)) {
    stop("ERROR: Define FASTP_PATH before running the script.")
}

if (!nzchar(trim_path)) {
    stop("ERROR: Define TRIM_DIR before running the script.")
}

filt_path <- file.path(trim_path, "filtered_reads")
report_path <- file.path(trim_path, "reports")

# Create output directories
dir.create(filt_path, recursive = TRUE, showWarnings = FALSE)
dir.create(report_path, recursive = TRUE, showWarnings = FALSE)

# Read input FASTQ files
fnFs <- sort(list.files(
    fastp_path,
    pattern = "_R1_trimmed.fastq.gz$",
    full.names = TRUE
))

fnRs <- sort(list.files(
    fastp_path,
    pattern = "_R2_trimmed.fastq.gz$",
    full.names = TRUE
))

sample.names <- sapply(
    strsplit(basename(fnFs), "_R1_"),
    `[`,
    1
)

# Define output file names
filtFs <- file.path(
    filt_path,
    paste0(sample.names, "_F_filt.fastq.gz")
)

filtRs <- file.path(
    filt_path,
    paste0(sample.names, "_R_filt.fastq.gz")
)

# Perform quality filtering and trimming
out <- filterAndTrim(
    fnFs,
    filtFs,
    fnRs,
    filtRs,
    truncLen = c(240, 240),
    maxN = 0,
    maxEE = c(2, 2),
    truncQ = 2,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = TRUE
)

# Save filtering summary
write.csv(
    out,
    file.path(report_path, "filter_summary_Cornell.csv")
)