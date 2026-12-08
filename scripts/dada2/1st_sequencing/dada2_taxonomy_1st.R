#!/usr/bin/env Rscript

# 1. Load DADA2
suppressPackageStartupMessages(library(dada2))

message("DADA2 version: ", packageVersion("dada2"))

# 2. Define paths
OUT <- Sys.getenv("DADA2_OUTPUT_DIR")
SILVADB <- Sys.getenv("SILVA_TRAINSET")
SILVASPASSIGN <- Sys.getenv("SILVA_SPECIES")

if (OUT == "" || SILVADB == "" || SILVASPASSIGN == "") {
  stop("Set DADA2_OUTPUT_DIR, SILVA_TRAINSET and SILVA_SPECIES environment variables.")
}

if (!dir.exists(OUT)) {
  stop("DADA2 output directory not found: ", OUT)
}

SEQTAB_FILE <- file.path(
  OUT, "sequence_tables", "asv_table_nochimera.rds"
)

TAX_DIR <- file.path(OUT, "taxonomy")
CHUNK_DIR <- file.path(TAX_DIR, "chunks")

dir.create(CHUNK_DIR, recursive = TRUE, showWarnings = FALSE)

# 3. Check input files
if (!file.exists(SEQTAB_FILE)) {
  stop("ASV table not found: ", SEQTAB_FILE)
}

if (!file.exists(SILVADB) || !file.exists(SILVASPASSIGN)) {
  stop("SILVA reference files not found.")
}

# 4. Load ASV sequences
message("Loading chimera-free ASV table...")

seqtab.nochim <- readRDS(SEQTAB_FILE)
sequences <- colnames(seqtab.nochim)

message("Samples: ", nrow(seqtab.nochim))
message("ASVs: ", length(sequences))

# 5. Define chunks
CHUNK_SIZE <- 1000L
NTHREADS <- 2L

chunks <- split(
  sequences,
  ceiling(seq_along(sequences) / CHUNK_SIZE)
)

chunk_files <- file.path(
  CHUNK_DIR,
  sprintf("taxa_chunk_%04d.rds", seq_along(chunks))
)

# 6. Assign taxonomy by chunk
for (i in seq_along(chunks)) {

  chunk_sequences <- chunks[[i]]
  chunk_file <- chunk_files[i]

  if (file.exists(chunk_file)) {
    previous <- tryCatch(readRDS(chunk_file),
                         error = function(e) NULL)

    if (!is.null(previous) &&
        identical(rownames(previous), chunk_sequences)) {
      message("Skipping completed chunk ", i)
      next
    }
  }

  message("Processing chunk ", i, "/", length(chunks))

  taxa_chunk <- assignTaxonomy(
    chunk_sequences,
    SILVADB,
    multithread = NTHREADS,
    tryRC = TRUE,
    minBoot = 80
  )

  taxa_chunk <- addSpecies(taxa_chunk, SILVASPASSIGN)

  saveRDS(taxa_chunk, chunk_file)

  rm(taxa_chunk)
  gc()
}

# 7. Combine taxonomy chunks
message("Combining taxonomy results...")

taxa_chunks <- lapply(chunk_files, readRDS)
taxa <- do.call(rbind, taxa_chunks)

taxa <- taxa[match(sequences, rownames(taxa)), , drop = FALSE]

if (!identical(rownames(taxa), sequences)) {
  stop("Combined taxonomy does not match ASV sequence order.")
}

# 8. Save taxonomy
saveRDS(taxa, file.path(TAX_DIR, "taxa.rds"))

write.table(
  taxa,
  file.path(TAX_DIR, "tax_table.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)

message("Taxonomy completed for first sequencing.")
message("ASVs: ", nrow(taxa))