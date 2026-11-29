#!/usr/bin/env Rscript
# 02_cibersortx_ref.R — REPRODUCTION (Aim 1) CIBERSORTx reference, built as
# closely as possible to Wu et al. 2021. For the method COMPARISON use
# scripts/02b_cibersortx_ref_compare.R instead (shared reference cells, config.R).
# Builds the single-cell reference sample file from the GEO counts, following
# their pipeline
# (Swarbricklab-code/BrCa_cell_atlas, ecotypes/generate_cell_barcode_lists +
#  extract_sparse_matrix_for_celltype_signatures):
#   * level "fine":  celltype_subset; every label containing "Cycling" or "MKI67"
#                    merged into one "Cycling" state  -> 46 types
#                    (Fig. 8a shows 46 states; the legend's "45" looks like a typo)
#                    Wu's Methods also move every neoplastic cell with a
#                    proliferation score > 0 into Cycling. GEO's "Cancer Cycling"
#                    label already is that assignment: an 11-gene z-scored score
#                    (BIRC5 ... UBE2C) > 0 agrees with it for 93.6% of the 24,489
#                    cancer cells (ref/checks/cycling_score.R, job 7137836).
#                    So the labels are used as published, not re-derived.
#   * level "major": celltype_major as-is (9 types)
#   * labels cleaned as Wu: spaces -> "_", "+" and "-" removed
#   * 15% of cells per cell type, set.seed(123), dplyr::sample_frac (as Wu)
#   * raw UMI counts (integers checked)
# Project-specific deviations (fixed decisions): symbols updated with
# utils_symbols.R (counts of merged symbols summed), genes restricted to
# resources/genes_common.txt.
#
# Usage: Rscript scripts/02_cibersortx_ref.R <fine|major> <out_dir>
#   writes <out_dir>/refsample.txt (GeneSymbol + one column per cell, header = label)
#          <out_dir>/refsample_cells.tsv (barcode, patient, label) for provenance

suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(dplyr)
})
source("scripts/utils_symbols.R")

args <- commandArgs(trailingOnly = TRUE)
level   <- match.arg(args[1], c("fine", "major"))
out_dir <- args[2]
wu_dir  <- Sys.getenv("WU_DIR", "data/raw/wu2021/Wu_etal_2021_BRCA_scRNASeq")
frac    <- as.numeric(Sys.getenv("SUBSAMPLE_FRACTION", "0.15"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ---- labels -------------------------------------------------------------
meta <- fread(file.path(wu_dir, "metadata.csv"))
setnames(meta, 1, "barcode")
lab <- if (level == "fine") meta$celltype_subset else meta$celltype_major
lab <- gsub(" ", "_", lab)
if (level == "fine")
  lab[grepl("Cycling", lab) | grepl("MKI67", lab)] <- "Cycling"
lab <- gsub("-", "", gsub(" ", "_", gsub("+", "", lab, fixed = TRUE)))
meta$label <- lab
msg("[labels] %s: %d cell types", level, length(unique(lab)))

# ---- subsample 15% per type (Wu: set.seed(123); group_by + sample_frac) --
set.seed(123)
sampled <- meta[, .(barcode, patient = orig.ident, label)] %>%
  group_by(label) %>% sample_frac(frac) %>% ungroup()
msg("[sample] %d of %d cells (%.0f%%)", nrow(sampled), nrow(meta), 100 * frac)
print(table(sampled$label))

# ---- counts ---------------------------------------------------------------
genes    <- readLines(file.path(wu_dir, "count_matrix_genes.tsv"))
barcodes <- readLines(file.path(wu_dir, "count_matrix_barcodes.tsv"))
# MatrixMarket triplets via fread (much faster than Matrix::readMM); keep only
# the sampled cells' entries
mtx  <- file.path(wu_dir, "count_matrix_sparse.mtx")
dims <- scan(mtx, what = integer(), skip = 1, nlines = 1, quiet = TRUE)
stopifnot(dims[1] == length(genes), dims[2] == length(barcodes))
keep_j <- match(sampled$barcode, barcodes)
stopifnot(!anyNA(keep_j))
tr <- fread(mtx, skip = 2, header = FALSE, col.names = c("i", "j", "x"))
stopifnot(nrow(tr) == dims[3])
tr <- tr[j %in% keep_j]
M <- sparseMatrix(i = tr$i, j = match(tr$j, keep_j), x = tr$x,
                  dims = c(length(genes), length(keep_j)),
                  dimnames = list(genes, sampled$barcode))
rm(tr); invisible(gc())
stopifnot(all(M@x == round(M@x)))
msg("[counts] %d genes x %d cells, integer counts OK", nrow(M), ncol(M))

# ---- symbol update (sum merged symbols), restrict to genes_common ---------
upd <- update_symbols(rownames(M))
f   <- factor(upd)
M   <- Matrix::fac2sparse(f) %*% M          # sums rows sharing an updated symbol
common <- readLines("resources/genes_common.txt")
miss <- setdiff(common, rownames(M))
if (length(miss)) stop(length(miss), " genes_common genes missing from scRNA, e.g. ", miss[1])
M <- M[common, ]
msg("[genes] %d genes (genes_common)", nrow(M))

# ---- write ------------------------------------------------------------------
fwrite(as.data.table(sampled), file.path(out_dir, "refsample_cells.tsv"), sep = "\t")
D <- as.matrix(M); storage.mode(D) <- "integer"
colnames(D) <- sampled$label
out <- data.table(GeneSymbol = rownames(D), D)
setnames(out, c("GeneSymbol", sampled$label))
fwrite(out, file.path(out_dir, "refsample.txt"), sep = "\t", quote = FALSE)
msg("[out] %s", file.path(out_dir, "refsample.txt"))
