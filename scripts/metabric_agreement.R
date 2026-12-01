# scripts/metabric_agreement.R
# =============================================================================
# PURPOSE
#   METABRIC has no answer key, so instead of accuracy we ask: how much do the
#   deconvolution methods AGREE with each other on the real tumours? If methods that
#   score well on pseudo-bulk disagree on METABRIC for a cell type, ecotypes built on
#   that type may change with the method.
#
# WHAT IT MEASURES (tumours present in EVERY method's file; inner join, logged)
#   Per cell type x method pair: Pearson r and Spearman rho across tumours (fractions are
#     skewed and zero-heavy, so Spearman is the robustness check), and each method's mean.
#     status: ok
#             constant_<method> / constant_both  a side never varies (r = NA)
#             sparse_<method> / sparse_both      a side is non-zero in < cfg$agree_min_nonzero
#                                                tumours; r is reported but driven by a few
#                                                tumours, so it does not count in the medians
#   Per cell type x method: mean fraction, frac_zero (share of tumours estimated exactly 0;
#     NNLS and CIBERSORTx tend to give many exact zeros), n_nonzero, sd.
#   Per cell type: median_pair_r over the `ok` pairs; types ranked from most (rank 1) to
#     least discordant. Types with no ok pair come last (status no_ok_pair).
#   Per tumour x method pair: Pearson r across cell types (whole-composition agreement);
#     the median per pair is in metabric_pair_summary.csv and the log.
#   Link plot (the key figure): per method x cell type, x = pseudo-bulk accuracy r (primary
#     truth, from score_pseudobulk.R; status ok only), y = METABRIC agreement with CIBERSORTx
#     (if CIBERSORTx is absent: with the mean of the other methods' estimates); only points
#     whose METABRIC status is ok are drawn (all are in the CSV). Skipped with a message if
#     pseudobulk_per_type.csv does not exist yet.
#
# BEFORE RUNNING
#   - At least one method has written metabric_<method>.csv to cfg$results_dir (for CIBERSORTx,
#     Steven's S-mode adjusted output via write_fractions()). Pairwise metrics need >= 2.
#   - Optional: scripts/score_pseudobulk.R run first, for the link plot.
#   - Light job (seconds); conda activate decon; run from the repo root.
#
# HOW TO RUN
#   Rscript scripts/metabric_agreement.R                  # arm from cfg$arm (ARM env var)
#   Rscript scripts/metabric_agreement.R reproduction     # override the arm
#   DEV_MODE=FALSE Rscript scripts/metabric_agreement.R   # full results (default is dev)
#   Methods in cfg$methods without a results file are skipped and listed in the log.
#
# OUTPUTS (cfg$agreement_dir = results/<arm>/agreement/; dev: ref/results_dev/<arm>/agreement/)
#   metabric_pairwise_per_type.csv     cell type x method pair: r, rho, means, status
#   metabric_per_method_per_type.csv   cell type x method: mean, sd, frac_zero
#   metabric_type_ranking.csv          cell type: median_pair_r etc., rank 1 = most discordant
#   metabric_per_tumour.csv            tumour x method pair: r across cell types
#   metabric_pair_summary.csv          per pair: median per-tumour r, median per-type r
#   metabric_link_accuracy_agreement.csv  data behind the link plot
#   plots/heatmap_pair_r.pdf, plots/median_pair_r.pdf, plots/link_accuracy_agreement.pdf
#   metabric_agreement_log.txt, sessionInfo.txt
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

# Optional arm override (must be set before config.R reads ARM)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  if (!args[1] %in% c("comparison", "reproduction"))
    stop('Usage: Rscript scripts/metabric_agreement.R [comparison|reproduction], not "', args[1], '"')
  Sys.setenv(ARM = args[1])
}
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

out_dir  <- here(cfg$agreement_dir)
plot_dir <- file.path(out_dir, "plots")
say <- make_logger(file.path(out_dir, "metabric_agreement_log.txt"))

r_paper  <- r_critical(cfg$score_paper_n)
r_strict <- cfg$score_r_strict
n_label  <- 8   # most discordant types labelled in the link plot
say(sprintf("metabric_agreement.R | %s", format(Sys.time())), cfg$arm_line,
    sprintf("Estimates: %s | outputs: %s", cfg$results_dir, cfg$agreement_dir), "")

# ---- 1. Load estimates -----------------------------------------------------------
paths <- find_methods(cfg$results_dir, "metabric", cfg$methods, say)
if (!length(paths)) stop("No METABRIC fraction files in ", cfg$results_dir)
est <- lapply(paths, read_fractions)
methods <- names(est)

# Agreed cell types: the simulator's truth columns for this arm (all labels), else the
# union of the files' columns (with a warning).
truth_file <- here(cfg$out_dir, "fold1_truth_cellfrac.csv")
if (file.exists(truth_file)) {
  types <- colnames(read_fractions(truth_file))
  say(sprintf("Cell types: %d, from %s", length(types), file.path(cfg$out_dir, "fold1_truth_cellfrac.csv")))
} else {
  types <- sort(Reduce(union, lapply(est, colnames)))
  say(sprintf("WARNING: %s not found; cell types = union of the files' columns (%d)",
              file.path(cfg$out_dir, "fold1_truth_cellfrac.csv"), length(types)))
}

# Inner join on tumour ID (order of the first file)
ids <- Reduce(intersect, lapply(est, rownames))
if (!length(ids)) stop("No tumour ID is shared by all METABRIC files")
for (m in methods) {
  dropped <- setdiff(rownames(est[[m]]), ids)
  say(sprintf("  %s: %d tumours in file, %d kept, %d dropped (not in every file)%s", m, nrow(est[[m]]),
              length(ids), length(dropped),
              if (length(dropped)) paste0(": ", paste(head(dropped, 10), collapse = ", "),
                                          if (length(dropped) > 10) ", ..." else "") else ""))
}
samples_file <- here("resources", "metabric_samples.txt")
if (file.exists(samples_file)) {
  listed <- readLines(samples_file)
  say(sprintf("  %d of %d tumours in resources/metabric_samples.txt are kept", sum(listed %in% ids), length(listed)))
}
est <- lapply(setNames(methods, methods), function(m) {
  x <- align_columns(est[[m]], types, m, say)
  x <- x[ids, , drop = FALSE]
  check_fractions(x, m, say)
  x
})
say(sprintf("Tumours used: %d | methods: %s", length(ids), paste(methods, collapse = ", ")), "")

# ---- 2. Per method x type ----------------------------------------------------------
per_method <- do.call(rbind, lapply(methods, function(m) data.frame(
  method = m, cell_type = types, mean_frac = colMeans(est[[m]]),
  median_frac = apply(est[[m]], 2, median), sd_frac = apply(est[[m]], 2, sd),
  frac_zero = colMeans(est[[m]] == 0), n_nonzero = colSums(est[[m]] > 0), row.names = NULL)))
write.csv(per_method, file.path(out_dir, "metabric_per_method_per_type.csv"), row.names = FALSE)
zero_tab <- sapply(methods, function(m) {
  pm <- per_method[per_method$method == m, ]
  c(mean_frac_zero = mean(pm$frac_zero), types_always_zero = sum(pm$frac_zero == 1))
})
say("Sparsity per method (mean share of exact zeros over types; types estimated 0 in every tumour):",
    capture.output(print(round(zero_tab, 3))), "")

if (length(methods) < 2) {
  say("Only one method found: pairwise agreement, ranking, per-tumour agreement and plots SKIPPED.")
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  say("", sprintf("Done. Outputs in %s", cfg$agreement_dir))
  quit(save = "no")
}

# ---- 3. Per type x method pair -------------------------------------------------------
pairs <- t(combn(methods, 2))
pair_name <- function(a, b) paste(a, "vs", b)
pair_status <- function(x, y, a, b) {
  side <- function(fx, fy) if (fx && fy) "both" else if (fx) a else b
  cx <- sd(x) == 0; cy <- sd(y) == 0
  if (cx || cy) return(paste0("constant_", side(cx, cy)))
  sx <- sum(x > 0) < cfg$agree_min_nonzero; sy <- sum(y > 0) < cfg$agree_min_nonzero
  if (sx || sy) return(paste0("sparse_", side(sx, sy)))
  "ok"
}
pairwise <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  a <- pairs[i, 1]; b <- pairs[i, 2]
  do.call(rbind, lapply(types, function(ct) {
    x <- est[[a]][, ct]; y <- est[[b]][, ct]
    data.frame(cell_type = ct, method_a = a, method_b = b, pair = pair_name(a, b), n_tumours = length(ids),
               mean_a = mean(x), mean_b = mean(y), r = safe_cor(x, y), rho = safe_cor(x, y, "spearman"),
               status = pair_status(x, y, a, b))
  }))
}))
write.csv(pairwise, file.path(out_dir, "metabric_pairwise_per_type.csv"), row.names = FALSE)

# ---- 4. Per type ranking ---------------------------------------------------------------
ranking <- do.call(rbind, lapply(types, function(ct) {
  p <- pairwise[pairwise$cell_type == ct, ]
  ok <- p$status == "ok"
  r <- p$r[ok]
  data.frame(cell_type = ct, n_pairs = nrow(p), n_pairs_ok = sum(ok),
             n_pairs_sparse = sum(startsWith(p$status, "sparse")),
             n_pairs_constant = sum(startsWith(p$status, "constant")),
             median_pair_r   = if (any(ok)) median(r) else NA_real_,
             min_pair_r      = if (any(ok)) min(r) else NA_real_,
             max_pair_r      = if (any(ok)) max(r) else NA_real_,
             median_pair_rho = if (any(ok)) median(p$rho[ok]) else NA_real_,
             mean_frac_all_methods = mean(per_method$mean_frac[per_method$cell_type == ct]),
             status = if (any(ok)) "ok" else "no_ok_pair")
}))
ranking <- ranking[order(ranking$median_pair_r, na.last = TRUE), ]
ranking$rank <- seq_len(nrow(ranking))
write.csv(ranking, file.path(out_dir, "metabric_type_ranking.csv"), row.names = FALSE)
rk <- ranking
rk[vapply(rk, is.numeric, logical(1))] <- lapply(rk[vapply(rk, is.numeric, logical(1))], round, 3)
say(sprintf(paste("Cell types ranked from most to least discordant (median pairwise r across tumours, ok pairs",
                  "only; a pair is ok if both methods vary and are non-zero in >= %d tumours):"), cfg$agree_min_nonzero),
    capture.output(print(rk[, c("rank", "cell_type", "n_pairs_ok", "n_pairs_sparse", "n_pairs_constant",
                                "median_pair_r", "min_pair_r", "max_pair_r", "median_pair_rho",
                                "mean_frac_all_methods", "status")],
                         row.names = FALSE)), "")

# ---- 5. Per tumour x pair ----------------------------------------------------------------
per_tumour <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  a <- pairs[i, 1]; b <- pairs[i, 2]
  data.frame(tumour = ids, method_a = a, method_b = b, pair = pair_name(a, b),
             r = rowwise_cor(est[[a]], est[[b]]))
}))
write.csv(per_tumour, file.path(out_dir, "metabric_per_tumour.csv"), row.names = FALSE)

pair_summary <- do.call(rbind, lapply(unique(pairwise$pair), function(p) {
  pt <- per_tumour[per_tumour$pair == p, ]; pw <- pairwise[pairwise$pair == p, ]
  ok <- pw$status == "ok"
  data.frame(pair = p, n_tumours = nrow(pt), median_tumour_r = median(pt$r, na.rm = TRUE),
             n_tumour_r_na = sum(is.na(pt$r)), n_types_ok = sum(ok),
             n_types_sparse = sum(startsWith(pw$status, "sparse")),
             n_types_constant = sum(startsWith(pw$status, "constant")),
             median_type_r = if (any(ok)) median(pw$r[ok]) else NA_real_,
             median_type_rho = if (any(ok)) median(pw$rho[ok]) else NA_real_)
}))
write.csv(pair_summary, file.path(out_dir, "metabric_pair_summary.csv"), row.names = FALSE)
ps <- pair_summary
ps[vapply(ps, is.numeric, logical(1))] <- lapply(ps[vapply(ps, is.numeric, logical(1))], round, 3)
say("Agreement per method pair (median per-tumour r across cell types; median per-type r across tumours, ok types):",
    capture.output(print(ps, row.names = FALSE)), "")

# ---- 6. Plots -------------------------------------------------------------------------------
type_levels <- rev(ranking$cell_type)   # most discordant at the top
pw <- pairwise
pw$cell_type <- factor(pw$cell_type, levels = type_levels)
pw$pair <- factor(pw$pair, levels = unique(pairwise$pair))
pw$fill <- ifelse(pw$status == "ok", pw$r, NA_real_)
pw$mark <- ifelse(startsWith(pw$status, "constant"), "×", ifelse(startsWith(pw$status, "sparse"), "s", ""))
p_hm <- ggplot(pw, aes(pair, cell_type, fill = fill)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = mark), size = 3, colour = "grey30") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-1, 1), na.value = "grey85", name = "Pearson r") +
  labs(title = sprintf("METABRIC agreement between methods (%d tumours; %s arm%s)", length(ids), cfg$arm,
                       if (cfg$dev_mode) ", DEV" else ""),
       subtitle = sprintf(paste("rows: most discordant (lowest median pairwise r) at the top; grey ×: a method",
                                "never varies; grey s: a method is non-zero in < %d tumours"), cfg$agree_min_nonzero),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(),
        plot.subtitle = element_text(size = 7))
save_pdf(p_hm, file.path(plot_dir, "heatmap_pair_r.pdf"), width = 4 + 0.9 * nrow(pairs), height = 10)

rd <- ranking[ranking$status == "ok", ]
rd$cell_type <- factor(rd$cell_type, levels = type_levels)
p_dot <- ggplot(rd, aes(median_pair_r, cell_type)) +
  geom_segment(aes(x = min_pair_r, xend = max_pair_r, yend = cell_type), colour = "grey60") +
  geom_point(size = 1.8) +
  geom_vline(xintercept = c(r_paper, r_strict), linetype = "dashed", colour = "grey40") +
  labs(title = "Median pairwise agreement per cell type (METABRIC)",
       subtitle = sprintf("point: median over %d method pairs; line: min-max; dashed: r = %.3f, %.2f",
                          nrow(pairs), r_paper, r_strict),
       x = "Pearson r across tumours", y = NULL) +
  theme_bw(base_size = 9)
save_pdf(p_dot, file.path(plot_dir, "median_pair_r.pdf"), width = 7, height = 10)

# Link plot: pseudo-bulk accuracy vs METABRIC agreement with CIBERSORTx (or the others' mean)
acc_file <- here(cfg$scores_dir, "pseudobulk_per_type.csv")
if (!file.exists(acc_file)) {
  say(sprintf("Link plot SKIPPED: %s not found (run scripts/score_pseudobulk.R first).",
              file.path(cfg$scores_dir, "pseudobulk_per_type.csv")))
} else {
  acc <- read.csv(acc_file, check.names = FALSE, stringsAsFactors = FALSE)
  acc <- acc[acc$is_primary & acc$status == "ok", c("method", "cell_type", "truth_type", "r")]
  names(acc)[names(acc) == "r"] <- "pseudobulk_r"
  use_cx <- "cibersortx" %in% methods
  comparator <- if (use_cx) "CIBERSORTx" else "the mean of the other methods"
  link_methods <- intersect(setdiff(methods, if (use_cx) "cibersortx"), unique(acc$method))
  no_acc <- setdiff(setdiff(methods, if (use_cx) "cibersortx"), unique(acc$method))
  if (length(no_acc)) say(sprintf("Link plot: no pseudo-bulk scores for %s (left out)", paste(no_acc, collapse = ", ")))
  if (use_cx) say("Link plot: cibersortx is the comparator, so it has no points of its own")
  link <- do.call(rbind, lapply(link_methods, function(m) {
    ref <- if (use_cx) est$cibersortx else Reduce(`+`, est[setdiff(methods, m)]) / (length(methods) - 1)
    data.frame(method = m, cell_type = types,
               metabric_agreement_r = sapply(types, function(ct) safe_cor(est[[m]][, ct], ref[, ct])),
               metabric_status = sapply(types, function(ct) pair_status(est[[m]][, ct], ref[, ct], m, "comparator")),
               row.names = NULL)
  }))
  link <- merge(acc[acc$method %in% link_methods, ], link, by = c("method", "cell_type"))
  link$discordant_rank <- ranking$rank[match(link$cell_type, ranking$cell_type)]
  link$comparator <- comparator
  write.csv(link, file.path(out_dir, "metabric_link_accuracy_agreement.csv"), row.names = FALSE)
  not_ok <- table(link$metabric_status[link$metabric_status != "ok"])
  say(sprintf("Link plot: %d method x type points with pseudo-bulk status ok; drawn: %d with METABRIC status ok; not drawn: %s",
              nrow(link), sum(link$metabric_status == "ok"),
              if (length(not_ok)) paste(sprintf("%s %d", names(not_ok), not_ok), collapse = ", ") else "none"),
      sprintf("  comparator: %s", comparator))

  ld <- link[link$metabric_status == "ok", ]
  ld$label <- ifelse(ld$discordant_rank <= n_label, ld$cell_type, NA)
  p_link <- ggplot(ld, aes(pseudobulk_r, metabric_agreement_r, colour = method)) +
    geom_vline(xintercept = c(r_paper, r_strict), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey80") +
    geom_point(size = 1.8, alpha = 0.8) +
    geom_text(aes(label = label), size = 2.2, vjust = -0.8, show.legend = FALSE, na.rm = TRUE) +
    labs(title = sprintf("Pseudo-bulk accuracy vs METABRIC agreement with %s", comparator),
         subtitle = sprintf(paste("%s arm%s. Dashed: r = %.3f (paper, p < 0.05 at n = %d) and %.2f (strict).",
                                  "Labelled: the %d most discordant types on METABRIC."),
                            cfg$arm, if (cfg$dev_mode) ", DEV" else "", r_paper, cfg$score_paper_n, r_strict, n_label),
         x = "pseudo-bulk accuracy: Pearson r (true vs estimated, primary truth)",
         y = sprintf("METABRIC: r with %s across tumours", comparator)) +
    theme_bw(base_size = 9) + theme(plot.subtitle = element_text(size = 7))
  save_pdf(p_link, file.path(plot_dir, "link_accuracy_agreement.pdf"), width = 8, height = 6.5)
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
say("", sprintf("Done. Outputs in %s", cfg$agreement_dir))
