# scripts/score_insample.R
# =============================================================================
# PURPOSE
#   How optimistic is the paper's accuracy check? Wu et al. (Extended Data Fig. 10a)
#   deconvolved 26 whole-tumour pseudo-bulks with a reference built from the SAME 26
#   tumours (in-sample) and reported a median per-type r of 0.64. Here each method
#   deconvolves the same 26 whole-tumour pseudo-bulks twice
#   (scripts/simulate_tumour_pseudobulk.R; run_<method>.R tumour_insample / tumour_heldout):
#     insample  reference from all 26 patients (the paper's design; the METABRIC reference)
#     heldout   each tumour with its fold's reference, which excludes that patient
#               (the same references as the main 500-mixture benchmark)
#   The mixtures are identical, so the difference in r is the optimism caused by the
#   test tumour's own cells being in the reference.
#
# WHAT IT MEASURES (primary truth per method, cfg$primary_truth; UMI for BayesPrism)
#   Per method x design x cell type: Pearson r across the 26 tumours (main), Spearman rho,
#   RMSE, bias. Reliable at r >= r_crit(26) (~0.388, the paper's bar, exactly n = 26 here)
#   and r >= score_r_strict (0.5).
#   Types scored: those testable in the main benchmark (present in >= score_min_present
#   of the fold mixtures), i.e. 43 of 46 in the comparison arm. status est_constant (the
#   estimate never varies) counts as a failure, as in score_pseudobulk.R.
#   Optimism per method: in-sample r minus held-out r per type (types ok in both designs):
#   median difference, number of types with in-sample > held-out, paired Wilcoxon p.
#   Per tumour: Pearson r across the scored types (the paper's per-sample check).
#
# BEFORE RUNNING
#   simulate_pseudobulk.R and simulate_tumour_pseudobulk.R for this arm, and at least one
#   method run in BOTH tumour modes (tumour_insample_<method>.csv and tumour_heldout_<method>.csv
#   in cfg$results_dir). Light job (seconds). Methods with only one design are skipped (logged).
#
# HOW TO RUN
#   DEV_MODE=FALSE Rscript scripts/score_insample.R               # arm from ARM (default comparison)
#   DEV_MODE=FALSE Rscript scripts/score_insample.R reproduction  # override the arm
#   Re-run whenever a method's tumour_* results change (e.g. after CIBERSORTx or BayesPrism).
#
# OUTPUTS (cfg$scores_dir = results/<arm>/scores/; dev: ref/results_dev/<arm>/scores/)
#   insample_per_type.csv     method x design x truth type x cell type metrics
#   insample_per_sample.csv   method x design x tumour: r across scored types, RMSE
#   insample_summary.csv      method x design: reliable types, median r, + main benchmark median r
#   insample_optimism.csv     per method: in-sample minus held-out r over types
#   plots/insample_vs_heldout.pdf   per type, held-out vs in-sample r (dumbbell), one panel per method
#   insample_log.txt, sessionInfo_insample.txt (score_pseudobulk.R owns sessionInfo.txt)
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  if (!args[1] %in% c("comparison", "reproduction"))
    stop('Usage: Rscript scripts/score_insample.R [comparison|reproduction], not "', args[1], '"')
  Sys.setenv(ARM = args[1])
}
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

out_dir  <- here(cfg$scores_dir)
plot_dir <- file.path(out_dir, "plots")
say <- make_logger(file.path(out_dir, "insample_log.txt"))
r_paper  <- r_critical(26)
r_strict <- cfg$score_r_strict
designs  <- c(heldout = "tumour_heldout", insample = "tumour_insample")
say(sprintf("score_insample.R | %s", format(Sys.time())), cfg$arm_line,
    sprintf("Truth: %s/tumours_truth_*.csv | estimates: %s | outputs: %s", cfg$out_dir, cfg$results_dir, cfg$scores_dir),
    sprintf("Thresholds: paper r >= %.3f (p < 0.05 at n = 26), strict r >= %.2f", r_paper, r_strict), "")

primary_of <- function(m) {
  p <- unname(cfg$primary_truth[m])
  if (length(p) == 0 || is.na(p)) "cell" else p
}

# ---- 1. Truth (26 tumours) and the types scored ----------------------------------
tf <- function(tt) here(cfg$out_dir, sprintf("tumours_truth_%sfrac.csv", tt))
if (!file.exists(tf("cell"))) stop("Run scripts/simulate_tumour_pseudobulk.R first (", tf("cell"), " not found)")
truth <- list(cell = read_fractions(tf("cell")), umi = read_fractions(tf("umi")))
for (tt in names(truth)) check_fractions(truth[[tt]], paste0("truth_", tt), say, truth = TRUE)
types <- colnames(truth$cell)
ids   <- rownames(truth$cell)
folds <- read.csv(here(cfg$out_dir, "patient_folds.csv"), stringsAsFactors = FALSE)
fold  <- setNames(folds$fold, folds$patient)[ids]

# Testable = the main benchmark's rule on the fold mixtures (present in >= score_min_present)
mix <- do.call(rbind, lapply(sort(unique(folds$fold)), function(k)
  read_fractions(here(cfg$out_dir, sprintf("fold%d_truth_cellfrac.csv", k)))))
scored <- types[colSums(mix[, types] > 0) >= cfg$score_min_present & apply(truth$cell, 2, sd) > 0]
say(sprintf("Truth: %d whole-tumour pseudo-bulks, %d cell types; scored: %d types testable in the main benchmark",
            length(ids), length(types), length(scored)),
    sprintf("  not scored (%d): %s", length(setdiff(types, scored)), paste(setdiff(types, scored), collapse = "; ")),
    sprintf("  tumours with the type present, median over scored types: %g of %d",
            median(colSums(truth$cell[, scored] > 0)), length(ids)), "")

# ---- 2. Estimates: methods with BOTH designs ----------------------------------------
paths <- lapply(designs, function(d) find_methods(cfg$results_dir, d, cfg$methods, say))
methods <- intersect(names(paths$heldout), names(paths$insample))
one_only <- setdiff(union(names(paths$heldout), names(paths$insample)), methods)
if (length(one_only)) say(sprintf("Skipped, only one design found: %s", paste(one_only, collapse = ", ")))
if (!length(methods)) stop("No method has both tumour_heldout_ and tumour_insample_ results in ", cfg$results_dir)
est <- lapply(setNames(methods, methods), function(m) lapply(setNames(names(designs), names(designs)), function(d) {
  x <- read_fractions(paths[[d]][[m]])
  x <- align_rows(align_columns(x, types, paste(m, d), say), ids, paste(m, d))
  check_fractions(x, paste(m, d), say)
  x
}))
say(sprintf("Methods scored (%d): %s | primary truth: %s", length(methods), paste(methods, collapse = ", "),
            paste(sprintf("%s = %s", methods, sapply(methods, primary_of)), collapse = ", ")), "")

# ---- 3. Per type --------------------------------------------------------------------
per_type <- do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(names(designs), function(d)
  do.call(rbind, lapply(names(truth), function(tt) do.call(rbind, lapply(scored, function(ct) {
    t <- truth[[tt]][, ct]; e <- est[[m]][[d]][, ct]
    data.frame(method = m, design = d, truth_type = tt, is_primary = tt == primary_of(m), cell_type = ct,
               n_present = sum(t > 0), mean_true = mean(t), mean_est = mean(e),
               r = safe_cor(t, e), rho = safe_cor(t, e, "spearman"),
               rmse = sqrt(mean((e - t)^2)), bias = mean(e - t),
               status = if (sd(e) == 0) "est_constant" else "ok")
  }))))))))
per_type$reliable_paper  <- per_type$status == "ok" & per_type$r >= r_paper
per_type$reliable_strict <- per_type$status == "ok" & per_type$r >= r_strict
prim <- per_type[per_type$is_primary, ]

# ---- 4. Per tumour (primary truth, scored types) -------------------------------------
per_sample <- do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(names(designs), function(d) {
  e <- est[[m]][[d]][, scored]; t <- truth[[primary_of(m)]][, scored]
  data.frame(method = m, design = d, truth_type = primary_of(m), sample = ids, fold = fold,
             r = rowwise_cor(t, e), rmse = sqrt(rowMeans((e - t)^2)))
}))))

# ---- 5. Summary and optimism ----------------------------------------------------------
main_file <- here(cfg$scores_dir, "pseudobulk_summary.csv")
main <- if (file.exists(main_file)) {
  s <- read.csv(main_file); s <- s[s$type_set == "own", ]; setNames(s$median_r_per_type, s$method)
} else { say("(no pseudobulk_summary.csv: run score_pseudobulk.R to add the main benchmark column)"); NULL }

summary_tab <- do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(names(designs), function(d) {
  pt <- prim[prim$method == m & prim$design == d, ]
  ps <- per_sample[per_sample$method == m & per_sample$design == d, ]
  data.frame(method = m, design = d, truth_type = primary_of(m), n_types_scored = nrow(pt),
             n_est_constant = sum(pt$status == "est_constant"),
             n_reliable_paper = sum(pt$reliable_paper), n_reliable_strict = sum(pt$reliable_strict),
             median_r_per_type = median(pt$r[pt$status == "ok"]),
             median_r_per_sample = median(ps$r, na.rm = TRUE),
             median_r_500_mixtures = if (is.null(main) || is.na(main[m])) NA_real_ else unname(main[m]),
             paper_n_reliable = cfg$paper_n_reliable, paper_median_r = cfg$paper_median_r)
}))))

optimism <- do.call(rbind, lapply(methods, function(m) {
  a <- prim[prim$method == m & prim$design == "insample", ]
  b <- prim[prim$method == m & prim$design == "heldout", ]
  stopifnot(identical(a$cell_type, b$cell_type))
  ok <- a$status == "ok" & b$status == "ok"
  diff <- a$r[ok] - b$r[ok]
  data.frame(method = m, n_types_both_ok = sum(ok),
             median_r_insample = median(a$r[ok]), median_r_heldout = median(b$r[ok]),
             median_diff = median(diff), mean_diff = mean(diff),
             n_insample_higher = sum(diff > 0),
             wilcoxon_p = if (sum(ok) >= 5) wilcox.test(a$r[ok], b$r[ok], paired = TRUE, exact = FALSE)$p.value else NA_real_)
}))

rnd <- function(df) { n <- vapply(df, is.numeric, logical(1)); df[n] <- lapply(df[n], function(v) signif(v, 3)); df }
say("Summary (primary truth; paper, CIBERSORTx in-sample: 32 of 46 reliable, median r 0.64):",
    capture.output(print(rnd(summary_tab[, 1:10]), row.names = FALSE)), "",
    "Optimism: in-sample minus held-out r per type (types ok in both designs):",
    capture.output(print(rnd(optimism), row.names = FALSE)), "")

write.csv(per_type,    file.path(out_dir, "insample_per_type.csv"),   row.names = FALSE)
write.csv(per_sample,  file.path(out_dir, "insample_per_sample.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "insample_summary.csv"),    row.names = FALSE)
write.csv(optimism,    file.path(out_dir, "insample_optimism.csv"),   row.names = FALSE)

# ---- 6. Plot: held-out vs in-sample r per type (dumbbell), one panel per method --------
# Two shades of one hue (held-out light, in-sample dark); validated as an ordinal pair.
col_design <- c(heldout = "#86b6ef", insample = "#1c5cab")
lab_design <- c(heldout = "Held out (reference excludes the tumour)",
                insample = "In-sample (paper's design)")
d <- prim[prim$status == "ok", c("method", "design", "cell_type", "r")]
row_order <- names(sort(tapply(d$r[d$design == "heldout"], d$cell_type[d$design == "heldout"], mean)))
d$cell_type <- factor(d$cell_type, levels = row_order)
d$method    <- factor(d$method, levels = methods)
w <- reshape(d, idvar = c("method", "cell_type"), timevar = "design", direction = "wide")
w <- w[complete.cases(w), ]   # a segment needs both ends (no constant estimate in either design)
pretty <- c(nnls = "NNLS", music = "MuSiC", music_allgene = "MuSiC, all genes", cibersortx = "CIBERSORTx",
            bayesprism = "BayesPrism")
lab_method <- setNames(sprintf("%s\nmedian r %.2f → %.2f", ifelse(methods %in% names(pretty), pretty[methods], methods),
                               optimism$median_r_heldout, optimism$median_r_insample), methods)
p <- ggplot() +
  geom_vline(xintercept = r_paper, linetype = "dashed", colour = "#8a8984", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#d9d8d3", linewidth = 0.4) +
  geom_segment(data = w, aes(x = r.heldout, xend = r.insample, y = cell_type, yend = cell_type),
               colour = "#b4b2a9", linewidth = 0.6) +
  geom_point(data = d, aes(r, cell_type, colour = design), size = 2) +
  scale_colour_manual(values = col_design, labels = lab_design, name = NULL) +
  facet_wrap(~ method, nrow = 1, labeller = labeller(method = lab_method)) +
  scale_x_continuous(limits = c(min(-0.2, min(d$r)), 1), breaks = seq(-0.5, 1, 0.5)) +
  labs(title = "Same 26 tumours, two references: held out vs in-sample (the paper's design)",
       subtitle = sprintf("Pearson r per cell type across 26 whole-tumour pseudo-bulks (%s arm%s). Dashed: r = %.3f (p < 0.05 at n = 26)",
                          cfg$arm, if (cfg$dev_mode) ", DEV" else "", r_paper),
       x = "Pearson r (true vs estimated fraction)", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "top", legend.justification = "left",
        panel.grid.major.y = element_line(colour = "#efeeea", linewidth = 0.3),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_line(colour = "#efeeea", linewidth = 0.3),
        plot.subtitle = element_text(size = 7.5, colour = "#52514e"), strip.text = element_text(size = 8),
        axis.text = element_text(colour = "#52514e"))
save_pdf(p, file.path(plot_dir, "insample_vs_heldout.pdf"), width = 3 + 2.6 * length(methods), height = 8.5)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_insample.txt"))
say(sprintf("Done. Outputs in %s", cfg$scores_dir))
