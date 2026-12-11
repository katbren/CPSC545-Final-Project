# scripts/run_nnls.R
# =============================================================================
# PURPOSE
#   Estimate cell-type fractions with plain non-negative least squares (NNLS):
#   the simplest deconvolution method, used as a transparent baseline.
#   Model: bulk expression of each marker gene = sum over cell types of
#          (amount of that type) x (that type's average expression profile).
#   NNLS finds the non-negative amounts that best fit; they are then rescaled
#   to sum to 1.
#
# WHAT IT ESTIMATES: FRACTION OF CELLS
#   Each type's profile is its AVERAGE RAW COUNTS PER CELL. A bulk sample built
#   from n_k cells of each type is then approximately sum(n_k x profile_k), so
#   the fitted amounts scale with the NUMBER OF CELLS. Score NNLS against
#   foldk_truth_cellfrac.csv (not the UMI fractions).
#
# MARKER GENES (settings in config.R, fixed in advance; do not tune on results)
#   For each cell type, genes are ranked by specificity:
#        (CPM in this type + 1) / (CPM in the next-highest type + 1)
#   using average CPM per cell, a gene must average >= nnls_min_cpm in the type,
#   and the top nnls_n_markers per type are kept. Markers are chosen from the
#   REFERENCE patients only, separately for each fold (no test-patient leakage).
#   Expect closely related states (e.g. CD8 T-cell subsets) to get weak markers.
#
# BEFORE RUNNING
#   - conda activate decon ; run from the repo root; on an interactive node.
#   - Pseudo-bulk mode: scripts/simulate_pseudobulk.R has been run.
#   - METABRIC mode: Steven's ref/metabric_linear.rds and resources/genes_common.txt exist.
#
# ANALYSIS ARMS (cfg$arm, config.R)
#   The reference includes only types with >= cfg$ref_min_patients patients (each
#   >= min_donor_cells cells): 2 in "comparison", 1 in "reproduction". Excluded types
#   are written as 0 and listed in the log.
#
# HOW TO RUN
#   Rscript scripts/run_nnls.R pseudobulk     # all folds, each with its own reference
#   Rscript scripts/run_nnls.R metabric       # METABRIC, reference from all 26 patients
#   Rscript scripts/run_nnls.R tumour_insample  # paper-style check: 26 whole-tumour pseudo-bulks,
#                                            #   reference from all 26 patients (in-sample)
#   Rscript scripts/run_nnls.R tumour_heldout   # the same 26, each with its fold's held-out reference
#   (tumour_* modes need scripts/simulate_tumour_pseudobulk.R; score with scripts/score_insample.R)
#   (No argument = pseudobulk.)  Other arm: ARM=reproduction Rscript scripts/run_nnls.R ...
#
# OUTPUTS (in cfg$results_dir = results/<arm>/fractions/; dev: ref/results_dev/<arm>/)
#   <dataset>_nnls.csv          samples x cell types, fractions (agreed format)
#   <dataset>_nnls_markers.csv  marker genes used, per job and cell type
#   <dataset>_nnls_log.txt      reference size, genes used, missing types, warnings
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(here)
  library(nnls)
})
source(here("scripts", "config.R"))
source(here("scripts", "deconv_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "pseudobulk"
dataset <- dataset_of(mode)   # output prefix: pseudobulk, metabric, tumour_insample, tumour_heldout

sc     <- load_sc(cfg)
common <- load_common_genes(cfg, required = (mode == "metabric"))
jobs   <- make_jobs(mode, cfg, unique(sc$meta$patient))
lib_all <- Matrix::colSums(sc$counts)        # library size per cell, on ALL genes

log_lines <- c(sprintf("NNLS | mode: %s | %s | %s", mode,
                       if (cfg$dev_mode) "DEV MODE" else "FULL RUN", format(Sys.time())),
               cfg$arm_line,
               sprintf("Settings: n_markers=%d, min_cpm=%g, scale_genes=%s, ref_max_cells=%d",
                       cfg$nnls_n_markers, cfg$nnls_min_cpm, cfg$nnls_scale_genes, cfg$ref_max_cells))
all_frac    <- list()
all_markers <- list()

# ---- Marker selection: top genes per type by specificity --------------------
select_markers <- function(mean_cpm, n_markers, min_cpm) {
  types    <- colnames(mean_cpm)
  top1     <- apply(mean_cpm, 1, max)
  top1_idx <- max.col(mean_cpm, ties.method = "first")
  top2     <- apply(mean_cpm, 1, function(v) sort(v, decreasing = TRUE)[2])
  setNames(lapply(seq_along(types), function(j) {
    own       <- mean_cpm[, j]
    next_best <- ifelse(top1_idx == j, top2, top1)   # highest expression in any OTHER type
    ratio     <- (own + 1) / (next_best + 1)
    ok        <- own >= min_cpm & ratio > 1
    head(names(sort(ratio[ok], decreasing = TRUE)), n_markers)
  }), types)
}

for (job in jobs) {
  check_bulk(job$bulk, job$name)

  # 1. Reference cells and genes for this job
  ref_idx <- select_reference_cells(sc$meta, job$ref_patients, cfg, job$seed)
  samp_log <- reference_sampling_log(sc$meta, job$ref_patients, ref_idx, cfg, job$seed, job$name)
  lab     <- sc$meta$label[ref_idx]
  genes   <- intersect(rownames(sc$counts), rownames(job$bulk))
  if (!is.null(common)) genes <- intersect(genes, common)
  X <- sc$counts[genes, ref_idx]
  ref_types <- sort(unique(lab))

  # 2. Profiles: average raw counts per cell, and average CPM per cell, per type
  G <- sparseMatrix(i = seq_along(lab), j = match(lab, ref_types), x = 1,
                    dims = c(length(lab), length(ref_types)))           # cells x types indicator
  n_per_type <- Matrix::colSums(G)
  mean_counts <- sweep(as.matrix(X %*% G), 2, n_per_type, "/")
  X_cpm       <- X %*% Diagonal(x = 1e6 / lib_all[ref_idx])
  mean_cpm    <- sweep(as.matrix(X_cpm %*% G), 2, n_per_type, "/")
  dimnames(mean_counts) <- dimnames(mean_cpm) <- list(genes, ref_types)

  # 3. Marker genes (from the reference patients only)
  markers_by_type <- select_markers(mean_cpm, cfg$nnls_n_markers, cfg$nnls_min_cpm)
  markers <- unique(unlist(markers_by_type))
  if (length(markers) == 0) stop(job$name, ": no marker genes passed the filters - check nnls_min_cpm")
  all_markers[[job$name]] <- data.frame(
    job = job$name,
    cell_type = rep(names(markers_by_type), lengths(markers_by_type)),
    gene = unlist(markers_by_type, use.names = FALSE))

  # 4. Fit NNLS for every bulk sample
  A <- mean_counts[markers, , drop = FALSE]
  B <- job$bulk[markers, , drop = FALSE]
  if (cfg$nnls_scale_genes) {
    s <- rowMeans(A); s[s == 0] <- 1
    A <- A / s; B <- B / s
  }
  coef <- t(vapply(seq_len(ncol(B)), function(i) nnls(A, B[, i])$x,
                   FUN.VALUE = numeric(ncol(A))))
  dimnames(coef) <- list(colnames(B), ref_types)
  tot  <- rowSums(coef)
  frac <- coef / ifelse(tot > 0, tot, NA)
  all_frac[[job$name]] <- frac

  # 5. Log what happened
  missing  <- setdiff(sc$cell_types, ref_types)
  few_mark <- names(markers_by_type)[lengths(markers_by_type) < cfg$nnls_n_markers]
  log_lines <- c(log_lines, "",
    sprintf("[%s] reference: %d cells from %d patients | genes shared with bulk: %d | markers used: %d",
            job$name, length(ref_idx), length(job$ref_patients), length(genes), length(markers)),
    sprintf("  types excluded from reference (< %d patients with >= %d cells; written as 0): %s",
            cfg$ref_min_patients, cfg$min_donor_cells,
            if (length(missing)) paste(missing, collapse = "; ") else "none"),
    sprintf("  types with fewer than %d markers: %s", cfg$nnls_n_markers,
            if (length(few_mark)) paste(sprintf("%s (%d)", few_mark,
                lengths(markers_by_type)[few_mark]), collapse = "; ") else "none"),
    sprintf("  samples NNLS could not fit (all zero): %d", sum(tot == 0)),
    samp_log)
  cat(sprintf("%s done: %d samples\n", job$name, ncol(B)))
}

frac_all <- stack_fractions(all_frac, sc$cell_types)
write_fractions(frac_all, sc$cell_types, here(cfg$results_dir, sprintf("%s_nnls.csv", dataset)))
write.csv(do.call(rbind, all_markers), here(cfg$results_dir, sprintf("%s_nnls_markers.csv", dataset)),
          row.names = FALSE)
writeLines(log_lines, here(cfg$results_dir, sprintf("%s_nnls_log.txt", dataset)))
cat(paste(log_lines, collapse = "\n"), "\n\nDone. Outputs in", cfg$results_dir, "\n")