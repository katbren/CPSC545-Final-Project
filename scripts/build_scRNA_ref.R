# build_reference_step1.R
# Step 1 of the shared single-cell reference: load the Wu et al. 2021 scRNA-seq
# counts and metadata, run basic checks, and print what the metadata contains.
# Nothing here decides the cell-type level yet; paste the printed output back
# so that decision can be made with the real column names.

library(Matrix)
library(here)
here()
# ---- 1. Point this at the folder holding the extracted GEO/SCP files ----
dir <- here("data", "raw", "wu2021", "Wu_etal_2021_BRCA_scRNASeq")
print(list.files(dir))   # check the file names first

# Find the files by pattern so exact names don't matter
mtx_file  <- list.files(dir, pattern = "\\.mtx(\\.gz)?$", full.names = TRUE)
gene_file <- list.files(dir, pattern = "genes|features", full.names = TRUE)
bc_file   <- list.files(dir, pattern = "barcodes", full.names = TRUE)
meta_file <- list.files(dir, pattern = "metadata", full.names = TRUE)
stopifnot(length(mtx_file) == 1, length(gene_file) == 1,
          length(bc_file) == 1, length(meta_file) >= 1)
# If there are two metadata files, set meta_file[1] or meta_file[2] by hand below

# ---- 2. Load ----
counts <- as(readMM(mtx_file), "CsparseMatrix")
g <- read.delim(gene_file, header = FALSE, stringsAsFactors = FALSE)
genes <- if (ncol(g) >= 2) g[[2]] else g[[1]]   # prefer gene symbols if present
barcodes <- read.delim(bc_file, header = FALSE, stringsAsFactors = FALSE)[[1]]
meta <- read.csv(meta_file[1], row.names = 1, stringsAsFactors = FALSE)

# Orientation: we want genes x cells
if (nrow(counts) != length(genes)) counts <- t(counts)
stopifnot(nrow(counts) == length(genes), ncol(counts) == length(barcodes))
dimnames(counts) <- list(genes, barcodes)

# ---- 3. Checks ----
cat("\nMatrix:", nrow(counts), "genes x", ncol(counts), "cells\n")
cat("Integer counts:", all(counts@x == round(counts@x)), "\n")
cat("Duplicated gene names:", sum(duplicated(genes)), "\n")
cat("Example gene names:", head(genes, 5), "\n")
cat("Barcodes found in metadata:", mean(barcodes %in% rownames(meta)) * 100, "%\n")
cat("Metadata rows:", nrow(meta), "\n")

# ---- 4. What's in the metadata? ----
cat("\nMetadata columns:\n"); print(colnames(meta))
cat("\nColumns with 2-100 distinct values (likely labels, patients, subtypes):\n")
for (col in colnames(meta)) {
  n <- length(unique(meta[[col]]))
  if (n > 1 && n <= 100) cat(sprintf("  %-25s %d levels\n", col, n))
}

# ---- 5. Save a raw, aligned copy for step 2 ----
meta <- meta[barcodes[barcodes %in% rownames(meta)], , drop = FALSE]
counts <- counts[, rownames(meta)]
dir.create("ref", showWarnings = FALSE)
saveRDS(list(counts = counts, meta = meta), "ref/wu_sc_raw.rds")
cat("\nSaved ref/wu_sc_raw.rds\n")