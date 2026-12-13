#!/usr/bin/env Rscript
# scripts/03_cibersortx_collect.R
# =============================================================================
# PURPOSE
#   Convert one CIBERSORTx run (ref/cibersortx/<run>/fractions/) into the shared
#   fraction format via deconv_utils.R::write_fractions(): rows = samples,
#   columns = cell types, rows sum to 1 (negatives clipped, rows renormalised).
#
# RUNS -> OUTPUT
#   wu_fine       results/reproduction/fractions/metabric_cibersortx_wu.csv        (46 types)
#   wu_major      results/reproduction/fractions/metabric_cibersortx_wu_major.csv  (9 types)
#   cmp_metabric  <cfg$results_dir>/metabric_cibersortx.csv           (comparison arm)
#   rep_fold<k>   as cmp_fold<k>, reproduction arm (ARM=reproduction): results/reproduction/fractions/
#   cmp_fold<k>   ref/cibersortx/cmp_fold<k>/fractions.csv, and once every fold in
#                 patient_folds.csv is done: <cfg$results_dir>/pseudobulk_cibersortx.csv
#                 (all folds stacked, as run_nnls.R / run_music.R do)
#   cmp_tumours_insample  <cfg$results_dir>/tumour_insample_cibersortx.csv  (in-sample check)
#   cmp_tumours_fold<k>   ref/cibersortx/<run>/fractions.csv; once all folds are done:
#                         <cfg$results_dir>/tumour_heldout_cibersortx.csv
#   The reproduction runs don't depend on config.R settings, so they always go
#   to results/reproduction/fractions (the reproduction arm's folder). The cmp_*
#   runs are comparison-arm only (02b_cibersortx_ref_compare.R enforces this).
#   Each output gets a *_qc.csv with P-value/Correlation/RMSE.
#
# HOW TO RUN   Rscript scripts/03_cibersortx_collect.R <run>   (the sbatch does this)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here("scripts", "deconv_utils.R"))
run <- commandArgs(trailingOnly = TRUE)[1]
fdir <- here("ref", "cibersortx", run, "fractions")
res_file <- file.path(fdir, "CIBERSORTx_Adjusted.txt")          # S-mode output
if (!file.exists(res_file)) res_file <- file.path(fdir, "CIBERSORTx_Results.txt")
res <- fread(res_file, check.names = FALSE)
setnames(res, 1, "sample")
qc_cols <- intersect(c("P-value", "Correlation", "RMSE"), names(res))
qc <- res[, c("sample", qc_cols), with = FALSE]
F <- as.matrix(res[, setdiff(names(res), c("sample", qc_cols)), with = FALSE])
rownames(F) <- res$sample

if (startsWith(run, "wu_")) {
  out <- here("results", "reproduction", "fractions",
              c(wu_fine = "metabric_cibersortx_wu.csv",
                wu_major = "metabric_cibersortx_wu_major.csv")[[run]])
  cell_types <- colnames(F)
} else if (startsWith(run, "cmp_") || startsWith(run, "rep_")) {
  source(here("scripts", "config.R"))
  want <- c(cmp_ = "comparison", rep_ = "reproduction")[[substr(run, 1, 4)]]
  if (cfg$arm != want) stop(run, " belongs to the ", want, " arm, but ARM = ", cfg$arm, call. = FALSE)
  labs <- fread(here("ref", "cibersortx", run, "data", "labels.tsv"))
  colnames(F) <- labs$label[match(colnames(F), labs$safe)]
  stopifnot(!anyNA(colnames(F)))
  cell_types <- labs$label
  out <- if (run == "cmp_metabric") here(cfg$results_dir, "metabric_cibersortx.csv")
         else if (grepl("_tumours_insample$", run)) here(cfg$results_dir, "tumour_insample_cibersortx.csv")
         else here("ref", "cibersortx", run, "fractions.csv")
} else stop("unknown run: ", run)

if (run %in% c("wu_fine", "wu_major", "cmp_metabric")) {   # METABRIC runs
  samples <- readLines(here("resources", "metabric_samples.txt"))
  stopifnot(setequal(rownames(F), samples))
  F <- F[samples, , drop = FALSE]
}
F[F < 0] <- 0
rs <- rowSums(F)
cat(sprintf("row sums before renormalising: %.4f - %.4f\n", min(rs), max(rs)))
F <- F / rs

write_fractions(F, cell_types, out)
fwrite(qc, sub("\\.csv$", "_qc.csv", out))
cat(sprintf("wrote %s: %d samples x %d cell types\n", out, nrow(F), length(cell_types)))

# per-fold runs (pseudo-bulk or held-out whole tumours): stack the folds into one file
# once all of them are collected
if (grepl("^(cmp|rep)_(tumours_)?fold", run)) {
  stem  <- sub("fold[0-9]+$", "fold", run)                       # e.g. cmp_fold, cmp_tumours_fold
  folds <- sort(unique(read.csv(here(cfg$out_dir, "patient_folds.csv"))$fold))
  fs <- here("ref", "cibersortx", paste0(stem, folds), "fractions.csv")
  if (all(file.exists(fs))) {
    all_f <- do.call(rbind, lapply(fs, function(f) as.matrix(read.csv(f, row.names = 1, check.names = FALSE))))
    pb <- here(cfg$results_dir, if (grepl("tumours_", run)) "tumour_heldout_cibersortx.csv"
                                else "pseudobulk_cibersortx.csv")
    write_fractions(all_f, cell_types, pb)
    fwrite(rbindlist(lapply(sub("\\.csv$", "_qc.csv", fs), fread)), sub("\\.csv$", "_qc.csv", pb))
    cat(sprintf("all %d folds done: wrote %s (%d samples)\n", length(fs), pb, nrow(all_f)))
  } else cat(sprintf("folds collected: %d of %d\n", sum(file.exists(fs)), length(fs)))
}
