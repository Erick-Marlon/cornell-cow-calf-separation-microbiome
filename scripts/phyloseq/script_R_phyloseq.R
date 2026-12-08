# ============================================================
# 1. CONFIGURATION
# ============================================================

BASE_DIR <- Sys.getenv("CORNELL_PROJECT_DIR")

if (BASE_DIR == "") {
  stop("Set the CORNELL_PROJECT_DIR environment variable.")
}

SEQ1_DIR <- Sys.getenv(
  "DADA2_SEQ1_DIR",
  unset = file.path(BASE_DIR, "2.0-dada2/1st_sequencing")
)

SEQ2_DIR <- Sys.getenv(
  "DADA2_SEQ2_DIR",
  unset = file.path(BASE_DIR, "2.0-dada2/2nd_sequencing")
)

METADATA_FILE <- Sys.getenv(
  "METADATA_FILE",
  unset = file.path(BASE_DIR, "data/Metadata_Cornell_Erick.csv")
)

OUTPUT_DIR <- Sys.getenv(
  "PHYLOSEQ_OUTPUT_DIR",
  unset = file.path(BASE_DIR, "3.0-phyloseq/ps_object")
)

REPORT_DIR <- Sys.getenv(
  "PHYLOSEQ_REPORT_DIR",
  unset = file.path(BASE_DIR, "3.0-phyloseq/reports")
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(phyloseq))

message("Directories configured.")


# ============================================================
# 2. LOAD DADA2 TABLES
# ============================================================

seqtab1 <- as.matrix(readRDS(file.path(
  SEQ1_DIR, "sequence_tables/asv_table_nochimera.rds"
)))

seqtab2 <- as.matrix(readRDS(file.path(
  SEQ2_DIR, "sequence_tables/asv_table_nochimera.rds"
)))

tax1 <- as.matrix(readRDS(file.path(
  SEQ1_DIR, "taxonomy/taxa.rds"
)))

tax2 <- as.matrix(readRDS(file.path(
  SEQ2_DIR, "taxonomy/taxa.rds"
)))

storage.mode(seqtab1) <- "numeric"
storage.mode(seqtab2) <- "numeric"

tax1 <- matrix(
  as.character(tax1),
  nrow = nrow(tax1),
  ncol = ncol(tax1),
  dimnames = dimnames(tax1)
)

tax2 <- matrix(
  as.character(tax2),
  nrow = nrow(tax2),
  ncol = ncol(tax2),
  dimnames = dimnames(tax2)
)

if (is.null(rownames(seqtab1)) ||
    is.null(rownames(seqtab2)) ||
    is.null(colnames(seqtab1)) ||
    is.null(colnames(seqtab2))) {
  stop("ASV tables must contain sample names and sequences.")
}

if (is.null(rownames(tax1)) ||
    is.null(rownames(tax2))) {
  stop("Taxonomy tables must contain sequences as row names.")
}

if (is.null(colnames(tax1)) ||
    is.null(colnames(tax2))) {
  stop("Taxonomy tables must contain ranks as columns.")
}

if (anyDuplicated(rownames(seqtab1)) ||
    anyDuplicated(rownames(seqtab2))) {
  stop("Duplicated sample names found within a DADA2 table.")
}

if (anyDuplicated(colnames(seqtab1)) ||
    anyDuplicated(colnames(seqtab2))) {
  stop("Duplicated sequences found within an ASV table.")
}

if (anyDuplicated(rownames(tax1)) ||
    anyDuplicated(rownames(tax2))) {
  stop("Duplicated sequences found in the taxonomy tables.")
}

message("Sequencing run 1: ", nrow(seqtab1), " samples; ",
        ncol(seqtab1), " ASVs.")
message("Sequencing run 2: ", nrow(seqtab2), " samples; ",
        ncol(seqtab2), " ASVs.")


# ============================================================
# 3. COMBINE ASV TABLES BY SEQUENCES
# ============================================================

sequence_samples <- c(rownames(seqtab1), rownames(seqtab2))

if (anyDuplicated(sequence_samples)) {
  stop("Duplicated sample names found between the two sequencing runs.")
}

all_sequences <- unique(c(colnames(seqtab1), colnames(seqtab2)))

otu_combined <- matrix(
  0,
  nrow = length(sequence_samples),
  ncol = length(all_sequences),
  dimnames = list(sequence_samples, all_sequences)
)

otu_combined[rownames(seqtab1), colnames(seqtab1)] <- seqtab1
otu_combined[rownames(seqtab2), colnames(seqtab2)] <- seqtab2

message("Combined ASV table: ",
        nrow(otu_combined), " samples; ",
        ncol(otu_combined), " unique sequences.")


# ============================================================
# 4. LOAD AND VALIDATE METADATA
# ============================================================

metadata <- read.csv(
  METADATA_FILE,
  sep = ";",
  fileEncoding = "UTF-8-BOM",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

required_columns <- c("Sample_ID", "Project_ID")

if (!all(required_columns %in% colnames(metadata))) {
  stop("Metadata must contain Sample_ID and Project_ID.")
}

metadata$Sample_ID <- trimws(as.character(metadata$Sample_ID))
metadata$Project_ID <- trimws(as.character(metadata$Project_ID))

metadata <- metadata[
  !is.na(metadata$Project_ID) & metadata$Project_ID != "",
  ,
  drop = FALSE
]

if (anyDuplicated(metadata$Project_ID)) {
  duplicated_ids <- unique(
    metadata$Project_ID[duplicated(metadata$Project_ID)]
  )

  write.csv(
    metadata[metadata$Project_ID %in% duplicated_ids, ],
    file.path(REPORT_DIR, "duplicated_Project_IDs.csv"),
    row.names = FALSE,
    na = ""
  )

  stop(
    "Duplicated Project_IDs found in metadata. ",
    "Check reports/duplicated_Project_IDs.csv."
  )
}

message("Valid metadata rows: ", nrow(metadata))
message("Duplicated Sample_IDs are preserved.")


# ============================================================
# 5. MATCH SAMPLES USING PROJECT_ID
# ============================================================

project_ids <- sub("_S[0-9]+$", "", sequence_samples)

if (anyDuplicated(project_ids)) {
  stop("Duplicated Project_IDs found among DADA2 samples.")
}

metadata_match <- match(project_ids, metadata$Project_ID)

sample_matching <- data.frame(
  Sequencing_Sample = sequence_samples,
  ProjectID = project_ids,
  Metadata_Match = !is.na(metadata_match),
  stringsAsFactors = FALSE
)

write.csv(
  sample_matching,
  file.path(REPORT_DIR, "sample_matching.csv"),
  row.names = FALSE
)

missing_samples <- sample_matching[
  !sample_matching$Metadata_Match,
  ,
  drop = FALSE
]

write.csv(
  missing_samples,
  file.path(REPORT_DIR, "samples_missing_from_metadata.csv"),
  row.names = FALSE
)

if (nrow(missing_samples) > 0) {
  stop(
    nrow(missing_samples),
    " sample(s) not found in metadata. ",
    "Check reports/samples_missing_from_metadata.csv."
  )
}

metadata_project <- metadata[metadata_match, , drop = FALSE]

rownames(metadata_project) <- project_ids
rownames(otu_combined) <- project_ids

projectID_sample_map <- data.frame(
  Sequencing_Sample = sequence_samples,
  ProjectID = project_ids,
  Sample_ID = metadata_project$Sample_ID,
  stringsAsFactors = FALSE
)

write.csv(
  projectID_sample_map,
  file.path(REPORT_DIR, "projectID_sample_map.csv"),
  row.names = FALSE,
  na = ""
)

message("All ", nrow(sample_matching),
        " samples were successfully matched to metadata.")


# ============================================================
# 6. COMBINE TAXONOMY TABLES
# ============================================================

all_tax_sequences <- unique(c(rownames(tax1), rownames(tax2)))
all_ranks <- unique(c(colnames(tax1), colnames(tax2)))

tax_combined <- matrix(
  NA_character_,
  nrow = length(all_tax_sequences),
  ncol = length(all_ranks),
  dimnames = list(all_tax_sequences, all_ranks)
)

tax_combined[rownames(tax1), colnames(tax1)] <- tax1
tax_combined[rownames(tax2), colnames(tax2)] <- tax2

shared_tax_sequences <- intersect(rownames(tax1), rownames(tax2))
common_ranks <- intersect(colnames(tax1), colnames(tax2))

taxonomy_conflicts <- list()
conflict_index <- 1

for (seq in shared_tax_sequences) {
  for (rank in common_ranks) {

    value1 <- tax1[seq, rank]
    value2 <- tax2[seq, rank]

    valid1 <- !is.na(value1) && nzchar(trimws(value1))
    valid2 <- !is.na(value2) && nzchar(trimws(value2))

    if (valid1 && valid2 && value1 != value2) {

      taxonomy_conflicts[[conflict_index]] <- data.frame(
        Sequence = seq,
        Rank = rank,
        Taxonomy_Run1 = value1,
        Taxonomy_Run2 = value2,
        stringsAsFactors = FALSE
      )

      conflict_index <- conflict_index + 1
      tax_combined[seq, rank] <- NA_character_

    } else if (!valid1 && valid2) {

      tax_combined[seq, rank] <- value2

    }
  }
}

if (length(taxonomy_conflicts) > 0) {
  taxonomy_conflicts_df <- do.call(rbind, taxonomy_conflicts)
} else {
  taxonomy_conflicts_df <- data.frame(
    Sequence = character(),
    Rank = character(),
    Taxonomy_Run1 = character(),
    Taxonomy_Run2 = character()
  )
}

write.csv(
  taxonomy_conflicts_df,
  file.path(REPORT_DIR, "taxonomy_conflicts.csv"),
  row.names = FALSE
)

message("Taxonomic sequences combined: ", nrow(tax_combined))
message("Taxonomy conflicts recorded: ",
        nrow(taxonomy_conflicts_df))


# ============================================================
# 7. ALIGN ASVs AND TAXONOMY
# ============================================================

missing_taxonomy <- setdiff(colnames(otu_combined), rownames(tax_combined))

if (length(missing_taxonomy) > 0) {
  stop(
    length(missing_taxonomy),
    " ASV sequence(s) have no matching entry in the taxonomy table."
  )
}

keep_sequences <- colSums(otu_combined) > 0
otu_combined <- otu_combined[, keep_sequences, drop = FALSE]

# IMPORTANT: align taxonomy by sequence BEFORE renaming.
tax_combined <- tax_combined[
  colnames(otu_combined),
  ,
  drop = FALSE
]

if (!identical(rownames(tax_combined), colnames(otu_combined))) {
  stop("ASV sequence order and taxonomy order do not match.")
}

asv_ids <- sprintf("ASV_%06d", seq_len(ncol(otu_combined)))

asv_sequence_map <- data.frame(
  ASV_ID = asv_ids,
  Sequence = colnames(otu_combined),
  stringsAsFactors = FALSE
)

write.csv(
  asv_sequence_map,
  file.path(REPORT_DIR, "asv_sequence_map.csv"),
  row.names = FALSE
)

# Rename both tables using the same validated order.
colnames(otu_combined) <- asv_ids
rownames(tax_combined) <- asv_ids

if (!identical(colnames(otu_combined), rownames(tax_combined))) {
  stop("Final alignment between ASVs and taxonomy failed.")
}

message("ASVs retained: ", ncol(otu_combined))


# ============================================================
# 8. CREATE AND SAVE PHYLOSEQ OBJECT
# ============================================================

otu_phyloseq <- otu_table(
  t(otu_combined),
  taxa_are_rows = TRUE
)

tax_phyloseq <- tax_table(tax_combined)
metadata_phyloseq <- sample_data(metadata_project)

ps_raw <- phyloseq(
  otu_phyloseq,
  tax_phyloseq,
  metadata_phyloseq
)

if (!setequal(sample_names(ps_raw), project_ids)) {
  stop("Samples in the phyloseq object do not match the expected samples.")
}

if (!setequal(taxa_names(ps_raw), asv_ids)) {
  stop("ASVs in the phyloseq object do not match the expected ASVs.")
}

saveRDS(
  ps_raw,
  file.path(OUTPUT_DIR, "ps_raw.rds")
)

saveRDS(
  otu_combined,
  file.path(OUTPUT_DIR, "asv_table_combined.rds")
)

saveRDS(
  tax_combined,
  file.path(OUTPUT_DIR, "tax_table_combined.rds")
)

message("Phyloseq object saved: ",
        file.path(OUTPUT_DIR, "ps_raw.rds"))


# ============================================================
# 9. FINAL REPORTS
# ============================================================

read_depth <- data.frame(
  ProjectID = rownames(otu_combined),
  Read_Depth = rowSums(otu_combined),
  stringsAsFactors = FALSE
)

write.csv(
  read_depth,
  file.path(REPORT_DIR, "read_depth_by_ProjectID.csv"),
  row.names = FALSE
)

summary_df <- data.frame(
  Metric = c(
    "Sequencing_samples",
    "Metadata_matches",
    "ASVs_retained",
    "Unique_sequences_before_filtering",
    "Taxonomy_conflicts",
    "Samples_with_zero_reads"
  ),
  Value = c(
    nrow(otu_combined),
    nrow(sample_matching),
    ncol(otu_combined),
    length(all_sequences),
    nrow(taxonomy_conflicts_df),
    sum(rowSums(otu_combined) == 0)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  summary_df,
  file.path(REPORT_DIR, "phyloseq_summary.csv"),
  row.names = FALSE
)

message("Process completed.")
message("Samples in phyloseq: ", nsamples(ps_raw))
message("ASVs in phyloseq: ", ntaxa(ps_raw))
message("Reports saved in: ", REPORT_DIR)