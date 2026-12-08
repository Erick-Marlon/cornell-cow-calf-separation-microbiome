#!/usr/bin/env Rscript

# 1. Load DADA2
suppressPackageStartupMessages(library(dada2))

message("DADA2 version: ", packageVersion("dada2"))
message("R version: ", R.version.string)

# 2. Define paths
INPUT <- Sys.getenv("DADA2_INPUT_DIR")
OUT <- Sys.getenv("DADA2_OUTPUT_DIR")

if (INPUT == "" || OUT == "") {
  stop("Set DADA2_INPUT_DIR and DADA2_OUTPUT_DIR environment variables.")
}

if (!dir.exists(INPUT)) {
  stop("Input directory not found: ", INPUT)
}

for (d in c("R", "error_models", "sequence_tables",
            "tracking", "figures")) {
  dir.create(file.path(OUT, d), recursive = TRUE,
             showWarnings = FALSE)
}

# 3. Load filtered reads
FWD_PATTERN <- "_F_filt.fastq.gz$"
REV_PATTERN <- "_R_filt.fastq.gz$"

filtFs <- sort(list.files(INPUT, pattern = FWD_PATTERN,
                          full.names = TRUE))
filtRs <- sort(list.files(INPUT, pattern = REV_PATTERN,
                          full.names = TRUE))

names(filtFs) <- sub(FWD_PATTERN, "", basename(filtFs))
names(filtRs) <- sub(REV_PATTERN, "", basename(filtRs))

if (length(filtFs) == 0 || length(filtRs) == 0 ||
    !setequal(names(filtFs), names(filtRs))) {
  stop("Missing reads or unmatched forward/reverse samples.")
}

filtRs <- filtRs[names(filtFs)]
sample.names <- names(filtFs)
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "16"))

message("Run: second sequencing")
message("Samples: ", length(sample.names))
message("Threads: ", ncores)

# 4. Learn run-specific error models
message("Learning error rates...")

errF <- learnErrors(filtFs, multithread = ncores)
errR <- learnErrors(filtRs, multithread = ncores)

saveRDS(errF, file.path(OUT, "error_models/errF.rds"))
saveRDS(errR, file.path(OUT, "error_models/errR.rds"))

pdf(file.path(OUT, "figures/error_rates.pdf"))
plotErrors(errF, nominalQ = TRUE)
plotErrors(errR, nominalQ = TRUE)
dev.off()

rm(errF, errR)
gc()

# 5. Infer ASVs
message("Inferring forward ASVs...")
errF <- readRDS(file.path(OUT, "error_models/errF.rds"))
dadaFs <- dada(filtFs, err = errF, multithread = ncores)
saveRDS(dadaFs, file.path(OUT, "R/dadaFs.rds"))
rm(errF)
gc()

message("Inferring reverse ASVs...")
errR <- readRDS(file.path(OUT, "error_models/errR.rds"))
dadaRs <- dada(filtRs, err = errR, multithread = ncores)
saveRDS(dadaRs, file.path(OUT, "R/dadaRs.rds"))
rm(errR)
gc()

# 6. Merge paired-end reads
message("Merging paired-end reads...")

mergers <- mergePairs(
  dadaFs, filtFs,
  dadaRs, filtRs,
  verbose = TRUE
)

saveRDS(mergers, file.path(OUT, "R/mergers.rds"))

# 7. Construct ASV table
message("Constructing ASV table...")

seqtab <- makeSequenceTable(mergers)

saveRDS(
  seqtab,
  file.path(OUT, "sequence_tables/sequence_table_before_chimera.rds")
)

message("Before chimera removal: ", paste(dim(seqtab), collapse = " x "))

# 8. Save read tracking
getN <- function(x) sum(getUniques(x))

track <- cbind(
  DADA2_FWD = sapply(dadaFs, getN),
  DADA2_REV = sapply(dadaRs, getN),
  Merged = sapply(mergers, getN),
  Final = rowSums(seqtab)
)

rownames(track) <- sample.names

write.table(
  track,
  file.path(OUT, "tracking/tracking_reads_before_chimera.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

rm(dadaFs, dadaRs, mergers, filtFs, filtRs)
gc()

# 9. Remove chimeras
message("Removing chimeras...")

seqtab.nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = ncores,
  verbose = TRUE
)

saveRDS(
  seqtab.nochim,
  file.path(OUT, "sequence_tables/asv_table_nochimera.rds")
)

message("After chimera removal: ",
        paste(dim(seqtab.nochim), collapse = " x "))

chimera_pct <- (1 - sum(seqtab.nochim) / sum(seqtab)) * 100
message(sprintf("Chimeras removed: %.2f%%", chimera_pct))

# 10. Finish
message("Stage 1 completed for second sequencing.")