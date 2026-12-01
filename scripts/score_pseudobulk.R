# scripts/score_pseudobulk.R
# =============================================================================
# PURPOSE
#   How accurately does each deconvolution method recover the KNOWN fractions of the
#   held-out pseudo-bulk mixtures (scripts/simulate_pseudobulk.R)? Each fold's mixtures
#   were deconvolved with a reference from the other folds' patients only.
#
# WHAT IT MEASURES (all mixtures from all folds pooled)
#   Per method x cell type x truth type ("cell" = fraction of cells, "umi" = fraction of UMIs):
#     n_present, mean_true, mean_est, Pearson r (main), Spearman rho, RMSE,
#     bias = mean(est - true) (+ = over-estimates), and r within each fold
#     (r_fold_min, r_fold_median, n_folds_pass_strict) to show spread across folds.
#     status: untestable   truth problem: sd(true) = 0 or present in < score_min_present
#                          mixtures. Not counted for or against the method.
#             est_constant the method's estimate never varies (e.g. always 0). Testable,
#                          FAILS both thresholds (r = NA).
#             ok
#     reliable_paper  = ok & r >= r_crit(score_paper_n)  (p < 0.05 at n = 26, ~0.388; Wu et al.)
#     reliable_strict = ok & r >= score_r_strict (0.5)
#     r and rho are reported wherever they are defined, also for untestable types,
#     but only `ok` rows count in the summary.
#   Primary truth per method: cfg$primary_truth (BayesPrism -> UMI fractions; others -> cell
#   fractions). Summaries and plots use the primary rows only; the other truth type is kept
#   in pseudobulk_per_type.csv as a sensitivity check.
#   Per mixture (primary truth): Pearson r across cell types between true and estimated
#   composition, and RMSE (the paper's per-sample correlation).
#   Summary, one row per method and type set:
#     own    each method's own testable types (ok + est_constant)
#     shared types with status ok for EVERY method found (fair comparison; e.g. drops types
#            a method could never put in its reference)
#   median_r_per_type is the median over `ok` types; est_constant types are counted in
#   n_est_constant (and fail both thresholds). est_mass_absent_types = average fraction a
#   method assigns to types that are never present in any mixture (false positives).
#
# SELF-TEST (always, before scoring): the truth is scored against itself; every ok type must
#   give r = 1, RMSE = 0, bias = 0, otherwise the script stops.
#
# BEFORE RUNNING
#   - scripts/simulate_pseudobulk.R has been run for this arm (truth files), and at least one
#     method has written pseudobulk_<method>.csv to cfg$results_dir.
#   - Light job (seconds, < 1 GB); conda activate decon; run from the repo root.
#
# HOW TO RUN
#   Rscript scripts/score_pseudobulk.R                  # arm from cfg$arm (ARM env var)
#   Rscript scripts/score_pseudobulk.R reproduction     # override the arm
#   DEV_MODE=FALSE Rscript scripts/score_pseudobulk.R   # full results (default is dev)
#   Methods in cfg$methods without a results file are skipped and listed in the log.
#
# OUTPUTS (cfg$scores_dir = results/<arm>/scores/; dev: ref/results_dev/<arm>/scores/)
#   pseudobulk_per_type.csv    method x truth_type x cell type metrics (is_primary marks the main one)
#   pseudobulk_per_fold.csv    the same metrics within each fold
#   pseudobulk_per_sample.csv  per mixture: r across cell types and RMSE (primary truth, both type sets)
#   pseudobulk_summary.csv     one row per method x type set, with the paper's values for reference
#   plots/heatmap_r.pdf        cell types x methods, fill = r; · paper threshold, * strict, × constant
#   plots/scatter_<method>.pdf true vs estimated per cell type (y = x line), points coloured by fold
#   plots/per_sample_r.pdf     per-mixture r by method
#   score_pseudobulk_log.txt, sessionInfo.txt
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

# Optional arm override (must be set before config.R reads ARM)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  if (!args[1] %in% c("comparison", "reproduction"))
    stop('Usage: Rscript scripts/score_pseudobulk.R [comparison|reproduction], not "', args[1], '"')
  Sys.setenv(ARM = args[1])
}
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

out_dir  <- here(cfg$scores_dir)
plot_dir <- file.path(out_dir, "plots")
say <- make_logger(file.path(out_dir, "score_pseudobulk_log.txt"))

r_paper  <- r_critical(cfg$score_paper_n)
r_strict <- cfg$score_r_strict
say(sprintf("score_pseudobulk.R | %s", format(Sys.time())), cfg$arm_line,
    sprintf("Truth: %s | estimates: %s | outputs: %s", cfg$out_dir, cfg$results_dir, cfg$scores_dir),
    sprintf("Thresholds: paper r >= %.3f (p < 0.05 at n = %d), strict r >= %.2f; testable if present in >= %d mixtures",
            r_paper, cfg$score_paper_n, r_strict, cfg$score_min_present), "")

primary_of <- function(m) {
  p <- unname(cfg$primary_truth[m])
  if (length(p) == 0 || is.na(p)) "cell" else p
}

# ---- 1. Truth: stack all folds -----------------------------------------------
folds_file <- here(cfg$out_dir, "patient_folds.csv")
if (!file.exists(folds_file))
  stop("No pseudo-bulk for this arm: ", file.path(cfg$out_dir, "patient_folds.csv"),
       " not found. Run scripts/simulate_pseudobulk.R first.")
folds <- sort(unique(read.csv(folds_file)$fold))

read_truth <- function(tt) {
  parts <- lapply(folds, function(k) {
    f <- here(cfg$out_dir, sprintf("fold%d_truth_%sfrac.csv", k, tt))
    if (!file.exists(f)) stop("Truth file missing: ", f)
    read_fractions(f)
  })
  if (!all(vapply(parts, function(p) identical(colnames(p), colnames(parts[[1]])), logical(1))))
    stop("Truth (", tt, "): cell-type columns differ between folds")
  list(x = do.call(rbind, parts), fold = rep(folds, vapply(parts, nrow, integer(1))))
}
tc <- read_truth("cell")
tu <- read_truth("umi")
if (!identical(rownames(tc$x), rownames(tu$x)) || !identical(colnames(tc$x), colnames(tu$x)))
  stop("Cell- and UMI-fraction truth files have different samples or cell types")
if (anyDuplicated(rownames(tc$x))) stop("Duplicated sample IDs across folds")
truth <- list(cell = tc$x, umi = tu$x)
fold  <- setNames(tc$fold, rownames(tc$x))
types <- colnames(truth$cell)
ids   <- rownames(truth$cell)
for (tt in names(truth)) check_fractions(truth[[tt]], paste0("truth_", tt), say, truth = TRUE)
never_present <- types[colSums(truth$cell) == 0]
say(sprintf("Truth: %d mixtures from %d folds (%s), %d cell types; never present in any mixture (%d): %s",
            length(ids), length(folds), paste(table(fold), collapse = "/"), length(types),
            length(never_present), if (length(never_present)) paste(never_present, collapse = "; ") else "none"))

# ---- 2. Metric functions -------------------------------------------------------
metrics <- function(t, e) {
  data.frame(n = length(t), n_present = sum(t > 0), mean_true = mean(t), mean_est = mean(e),
             r = safe_cor(t, e), rho = safe_cor(t, e, "spearman"),
             rmse = sqrt(mean((e - t)^2)), bias = mean(e - t))
}

# est, tru: samples x types (same order). Returns list(per_type, per_fold).
score_method <- function(est, tru, fold) {
  per_fold <- do.call(rbind, lapply(types, function(ct) {
    do.call(rbind, lapply(split(seq_along(fold), fold), function(i)
      cbind(cell_type = ct, fold = fold[i[1]], metrics(tru[i, ct], est[i, ct]))))
  }))
  per_type <- do.call(rbind, lapply(types, function(ct) {
    t <- tru[, ct]; e <- est[, ct]
    m  <- metrics(t, e)
    fr <- per_fold$r[per_fold$cell_type == ct]
    m$status <- if (sd(t) == 0 || m$n_present < cfg$score_min_present) "untestable"
                else if (sd(e) == 0) "est_constant" else "ok"
    cbind(cell_type = ct, m,
          r_fold_min          = if (all(is.na(fr))) NA_real_ else min(fr, na.rm = TRUE),
          r_fold_median       = if (all(is.na(fr))) NA_real_ else median(fr, na.rm = TRUE),
          n_folds_scored      = sum(!is.na(fr)),
          n_folds_pass_strict = sum(fr >= r_strict, na.rm = TRUE))
  }))
  per_type$reliable_paper  <- per_type$status == "ok" & !is.na(per_type$r) & per_type$r >= r_paper
  per_type$reliable_strict <- per_type$status == "ok" & !is.na(per_type$r) & per_type$r >= r_strict
  list(per_type = per_type, per_fold = per_fold)
}

# ---- 3. Self-test: truth scored against itself ---------------------------------
for (tt in names(truth)) {
  st <- score_method(truth[[tt]], truth[[tt]], fold)$per_type
  ok <- st$status == "ok"
  bad <- st$cell_type[ok & (abs(st$r - 1) > 1e-9 | st$rmse > 1e-12 | abs(st$bias) > 1e-12)]
  if (length(bad) || any(st$status == "est_constant"))
    stop("SELF-TEST FAILED (", tt, " truth vs itself): ",
         paste(c(bad, st$cell_type[st$status == "est_constant"]), collapse = "; "))
  ps <- rowwise_cor(truth[[tt]], truth[[tt]])
  if (any(abs(ps - 1) > 1e-9, na.rm = TRUE)) stop("SELF-TEST FAILED (", tt, "): per-sample r != 1")
  say(sprintf("Self-test passed (%s truth vs itself): %d ok types all r = 1, RMSE = 0, bias = 0; %d untestable",
              tt, sum(ok), sum(st$status == "untestable")))
}
say("")

# ---- 4. Load estimates ----------------------------------------------------------
paths <- find_methods(cfg$results_dir, "pseudobulk", cfg$methods, say)
if (!length(paths)) stop("No pseudo-bulk fraction files to score in ", cfg$results_dir)
est <- lapply(names(paths), function(m) {
  x <- read_fractions(paths[[m]])
  x <- align_columns(x, types, m, say)
  x <- align_rows(x, ids, m)
  check_fractions(x, m, say)
  x
})
names(est) <- names(paths)
methods <- names(est)
say(sprintf("Primary truth: %s", paste(sprintf("%s = %s", methods, sapply(methods, primary_of)), collapse = ", ")), "")

# ---- 5. Per type and per fold ----------------------------------------------------
res <- lapply(methods, function(m) lapply(names(truth), function(tt) {
  s <- score_method(est[[m]], truth[[tt]], fold)
  lab <- data.frame(method = m, truth_type = tt, is_primary = tt == primary_of(m))
  list(per_type = cbind(lab, s$per_type), per_fold = cbind(lab, s$per_fold))
}))
res <- unlist(res, recursive = FALSE)
per_type <- do.call(rbind, lapply(res, `[[`, "per_type"))
per_fold <- do.call(rbind, lapply(res, `[[`, "per_fold"))
prim <- per_type[per_type$is_primary, ]

# ---- 6. Type sets -----------------------------------------------------------------
own_types <- lapply(setNames(methods, methods), function(m)
  prim$cell_type[prim$method == m & prim$status != "untestable"])
ok_by_method <- lapply(setNames(methods, methods), function(m) prim$cell_type[prim$method == m & prim$status == "ok"])
shared <- Reduce(intersect, ok_by_method)
shared <- types[types %in% shared]
not_shared <- setdiff(Reduce(union, own_types), shared)
say(sprintf("Shared type set: %d types with status ok for all %d method(s).", length(shared), length(methods)))
for (ct in not_shared) {
  st <- prim[prim$cell_type == ct, ]
  say(sprintf("  not shared: %s (%s)", ct, paste(sprintf("%s %s", st$method, st$status), collapse = ", ")))
}

# ---- 7. Per sample (primary truth) ----------------------------------------------
per_sample <- do.call(rbind, lapply(methods, function(m) {
  tru <- truth[[primary_of(m)]]
  do.call(rbind, lapply(c("own", "shared"), function(ts) {
    ty <- if (ts == "own") own_types[[m]] else shared
    if (length(ty) < 3) return(NULL)
    e <- est[[m]][, ty, drop = FALSE]; t <- tru[, ty, drop = FALSE]
    data.frame(method = m, truth_type = primary_of(m), type_set = ts, sample = ids, fold = fold,
               n_types = length(ty), r = rowwise_cor(t, e), rmse = sqrt(rowMeans((e - t)^2)))
  }))
}))

# ---- 8. Summary ---------------------------------------------------------------------
summary_tab <- do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(c("own", "shared"), function(ts) {
  ty <- if (ts == "own") own_types[[m]] else shared
  pt <- prim[prim$method == m & prim$cell_type %in% ty, ]
  ps <- per_sample[per_sample$method == m & per_sample$type_set == ts, ]
  tru <- truth[[primary_of(m)]]
  data.frame(
    method = m, truth_type = primary_of(m), type_set = ts,
    n_types_testable  = length(ty),
    n_est_constant    = sum(pt$status == "est_constant"),
    n_reliable_paper  = sum(pt$reliable_paper),
    n_reliable_strict = sum(pt$reliable_strict),
    median_r_per_type   = if (any(pt$status == "ok")) median(pt$r[pt$status == "ok"]) else NA_real_,
    median_r_per_sample = if (nrow(ps)) median(ps$r, na.rm = TRUE) else NA_real_,
    overall_RMSE      = if (length(ty)) sqrt(mean((est[[m]][, ty] - tru[, ty])^2)) else NA_real_,
    est_mass_absent_types = if (length(never_present)) mean(rowSums(est[[m]][, never_present, drop = FALSE])) else 0,
    r_threshold_paper = r_paper, r_threshold_strict = r_strict,
    paper_n_reliable  = cfg$paper_n_reliable, paper_median_r = cfg$paper_median_r)
}))))

num <- vapply(summary_tab, is.numeric, logical(1))
show <- summary_tab
show[num] <- lapply(show[num], function(v) round(v, 3))
say("", "Summary (primary truth; paper: 32 reliable types, median r 0.64):",
    capture.output(print(show[, c("method", "truth_type", "type_set", "n_types_testable", "n_est_constant",
                                  "n_reliable_paper", "n_reliable_strict", "median_r_per_type",
                                  "median_r_per_sample", "overall_RMSE", "est_mass_absent_types")],
                         row.names = FALSE)))

# Sensitivity: how much does the cell- vs UMI-fraction truth change the per-type r?
sens <- do.call(rbind, lapply(methods, function(m) {
  a <- per_type[per_type$method == m & per_type$truth_type == "cell", ]
  b <- per_type[per_type$method == m & per_type$truth_type == "umi", ]
  ok <- a$status == "ok" & b$status == "ok"
  data.frame(method = m, primary = primary_of(m), median_r_cell = median(a$r[ok]),
             median_r_umi = median(b$r[ok]), n_reliable_paper_cell = sum(a$reliable_paper),
             n_reliable_paper_umi = sum(b$reliable_paper))
}))
sens[vapply(sens, is.numeric, logical(1))] <- lapply(sens[vapply(sens, is.numeric, logical(1))], round, 3)
say("", "Sensitivity check, cell- vs UMI-fraction truth (own testable types):",
    capture.output(print(sens, row.names = FALSE)))

# ---- 9. Write tables ------------------------------------------------------------------
write.csv(per_type,    file.path(out_dir, "pseudobulk_per_type.csv"),   row.names = FALSE)
write.csv(per_fold,    file.path(out_dir, "pseudobulk_per_fold.csv"),   row.names = FALSE)
write.csv(per_sample,  file.path(out_dir, "pseudobulk_per_sample.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "pseudobulk_summary.csv"),    row.names = FALSE)

# ---- 10. Plots --------------------------------------------------------------------------
# (a) Heatmap: cell types x methods. Rows ordered by mean r across methods.
hm <- prim
hm$fill <- ifelse(hm$status == "ok", hm$r, NA_real_)
hm$mark <- ifelse(hm$status == "est_constant", "×",
           ifelse(hm$reliable_strict, "*", ifelse(hm$reliable_paper, "·", "")))
row_order <- names(sort(tapply(hm$fill, hm$cell_type, function(v) mean(v, na.rm = TRUE)), na.last = FALSE))
row_order <- c(setdiff(types, row_order), row_order)
hm$cell_type <- factor(hm$cell_type, levels = row_order)
hm$method <- factor(hm$method, levels = methods)
p_hm <- ggplot(hm, aes(method, cell_type)) +
  geom_tile(aes(fill = fill), colour = "white") +
  geom_tile(data = hm[hm$status == "est_constant", ], fill = "grey45", colour = "white") +
  geom_text(aes(label = mark, colour = status == "est_constant"), size = 4, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-1, 1), na.value = "grey85", name = "Pearson r") +
  labs(title = sprintf("Pseudo-bulk accuracy per cell type (%s arm%s)", cfg$arm, if (cfg$dev_mode) ", DEV" else ""),
       subtitle = sprintf("· r ≥ %.3f (paper, p < 0.05 at n = %d)   * r ≥ %.2f (strict)\n× estimate constant (fails)   light grey: untestable",
                          r_paper, cfg$score_paper_n, r_strict),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(),
        plot.subtitle = element_text(size = 7))
save_pdf(p_hm, file.path(plot_dir, "heatmap_r.pdf"), width = 4 + 0.8 * length(methods), height = 10)

# (b) True vs estimated, one PDF per method, faceted by cell type
for (m in methods) {
  tt  <- primary_of(m)
  pt  <- prim[prim$method == m, ]
  lab <- setNames(ifelse(pt$status == "ok", sprintf("%s\nr = %.2f", pt$cell_type, pt$r),
                         sprintf("%s\n(%s)", pt$cell_type, pt$status)), pt$cell_type)
  d <- data.frame(cell_type = rep(types, each = length(ids)), fold = factor(rep(fold, length(types))),
                  true = as.vector(truth[[tt]]), est = as.vector(est[[m]]))
  d$panel <- factor(lab[d$cell_type], levels = lab[types])
  p <- ggplot(d, aes(true, est, colour = fold)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(size = 0.5, alpha = 0.5) +
    facet_wrap(~ panel, scales = "free", ncol = 7) +
    labs(title = sprintf("%s: true vs estimated fraction (truth = %s fractions; %s arm%s)", m, tt, cfg$arm,
                         if (cfg$dev_mode) ", DEV" else ""),
         x = "true fraction", y = "estimated fraction") +
    theme_bw(base_size = 7) + theme(strip.text = element_text(size = 5))
  save_pdf(p, file.path(plot_dir, sprintf("scatter_%s.pdf", m)), width = 16, height = 16)
}

# (c) Per-sample r by method
bp <- per_sample[!is.na(per_sample$r), ]
bp$method <- factor(bp$method, levels = methods)
p_bp <- ggplot(bp, aes(method, r)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ type_set, labeller = labeller(type_set = c(own = "own testable types", shared = "shared types"))) +
  geom_hline(yintercept = cfg$paper_median_r, linetype = "dashed", colour = "grey40") +
  labs(title = "Per-mixture correlation across cell types (true vs estimated composition)",
       subtitle = sprintf("dashed: paper median r = %.2f (Wu et al.); %s arm%s", cfg$paper_median_r, cfg$arm,
                          if (cfg$dev_mode) ", DEV" else ""),
       x = NULL, y = "Pearson r per mixture") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p_bp, file.path(plot_dir, "per_sample_r.pdf"), width = 3 + 1.2 * length(methods), height = 4.5)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
say("", sprintf("Done. Outputs in %s", cfg$scores_dir))
