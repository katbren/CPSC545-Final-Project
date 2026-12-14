# scripts/compare_distributions.R
# =============================================================================
# PURPOSE
#   Reviewer feedback: do pseudo-bulk and METABRIC differ in their cell-type make-up
#   or in how genes behave? If they do, pseudo-bulk accuracy may not carry over to
#   METABRIC. Two checks:
#
#   A. COMPOSITION. True pseudo-bulk fractions (500 held-out mixtures; cell and UMI
#      fractions) against each method's METABRIC estimates, per cell type and per lineage.
#      Also the subtype mix of the pseudo-bulk templates (Wu patients) vs METABRIC.
#      Coverage: share of METABRIC tumours whose lineage fraction falls outside the
#      1st-99th percentile range of the pseudo-bulk truth (cell fractions; UMI for BayesPrism).
#
#   D. MARKER GENES ACROSS PLATFORMS. Marker set per cell type = the NNLS markers chosen
#      from all 26 reference patients for METABRIC (<results_dir>/metabric_nnls_markers.csv;
#      top cfg$nnls_n_markers per type by specificity, chosen before any results). Per type:
#        low_on_array  share of its markers whose mean METABRIC log2 is in the bottom 25%
#                      of all shared genes (near the array's background)
#        coherence_pb  median pairwise Spearman between its markers across the pseudo-bulks
#                      (log2 CPM + 1); markers of one type should rise and fall together
#        coherence_mb  the same across METABRIC tumours (log2 as distributed)
#      Gene level: Spearman of mean expression (pseudo-bulk vs METABRIC) over all shared
#      genes and over marker genes.
#      Link: Spearman, across cell types, of coherence_mb / low_on_array with METABRIC
#      agreement (metabric_type_ranking.csv median_pair_r; agreement with CIBERSORTx per
#      method) and with pseudo-bulk accuracy (median primary r over methods).
#
# HOW TO RUN (minutes, ~3 GB; use sbatch, not the login node)
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/07_compare_distributions.sbatch
#   Run after score_pseudobulk.R and metabric_agreement.R for the same arm.
#
# INPUTS
#   <out_dir>/fold*_bulk.rds, fold*_truth_{cellfrac,umifrac}.csv, fold*_sample_log.csv,
#   patient_folds.csv; ref/metabric_log2.rds; resources/metabric_clinical.tsv;
#   <results_dir>/metabric_<method>.csv, metabric_nnls_markers.csv;
#   <agreement_dir>/metabric_type_ranking.csv, metabric_pairwise_per_type.csv;
#   <scores_dir>/pseudobulk_per_type.csv
#
# OUTPUTS (results/<arm>/distributions/; dev: ref/results_dev/<arm>/distributions/)
#   composition_by_lineage.csv   source x lineage: mean, median, q10, q90, share outside truth range
#   composition_by_type.csv      cell type: mean true fraction (pseudo-bulk) and mean per method (METABRIC)
#   subtype_mix.csv              ER+/HER2+/TNBC share: pseudo-bulk templates vs METABRIC
#   marker_platform_by_type.csv  cell type: n markers, low_on_array, coherence_pb, coherence_mb, agreement, accuracy
#   gene_level_summary.csv       gene-mean correlations between platforms
#   link_tests.csv               Spearman tests of the link questions above
#   plots/composition_lineage.pdf, plots/marker_coherence.pdf, plots/coherence_vs_agreement.pdf,
#   plots/gene_means.pdf, compare_distributions_log.txt, sessionInfo.txt
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))
source(here("scripts", "deconv_utils.R"))
source(here("scripts", "utils_symbols.R"))

out_dir <- here(dirname(cfg$scores_dir), "distributions")
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
say <- make_logger(file.path(out_dir, "compare_distributions_log.txt"))
say(sprintf("compare_distributions.R | %s | %s", format(Sys.time()), cfg$arm_line))

lineage_of <- function(x) {
  out <- rep("Other", length(x))
  out[grepl("^B cells|^Plasmablasts", x)] <- "B/plasma cells"
  out[grepl("^CAFs", x)] <- "CAFs"
  out[grepl("^Cancer", x)] <- "Cancer"
  out[x == "Cycling"] <- "Cycling"
  out[grepl("^Endothelial", x)] <- "Endothelial"
  out[x %in% c("Luminal Progenitors", "Mature Luminal", "Myoepithelial")] <- "Normal epithelial"
  out[grepl("^Myeloid", x)] <- "Myeloid"
  out[grepl("^PVL", x)] <- "PVL"
  out[grepl("^T_cells", x)] <- "T/NK cells"
  out
}
spear <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(c(rho = NA, p = NA, n = sum(ok)))
  t <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(t$estimate), p = t$p.value, n = sum(ok))
}

# ---- Load pseudo-bulk ---------------------------------------------------------------
pb_dir <- here(cfg$out_dir)
folds <- sort(sub("_bulk.rds$", "", list.files(pb_dir, "^fold[0-9]+_bulk.rds$")))
if (!length(folds)) stop("no pseudo-bulk folds in ", pb_dir)
rd <- function(f) as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
truth_cell <- do.call(rbind, lapply(folds, function(f) rd(file.path(pb_dir, paste0(f, "_truth_cellfrac.csv")))))
truth_umi  <- do.call(rbind, lapply(folds, function(f) rd(file.path(pb_dir, paste0(f, "_truth_umifrac.csv")))))
pb_counts  <- do.call(cbind, lapply(folds, function(f) readRDS(file.path(pb_dir, paste0(f, "_bulk.rds")))))
# pseudo-bulk keeps the original scRNA symbols: update them as every method does (make_jobs)
pb_counts  <- update_row_symbols(as.matrix(pb_counts))
templates  <- do.call(rbind, lapply(folds, function(f) read.csv(file.path(pb_dir, paste0(f, "_sample_log.csv")))))
pf <- read.csv(file.path(pb_dir, "patient_folds.csv"), stringsAsFactors = FALSE)
types <- colnames(truth_cell)
say(sprintf("Pseudo-bulk: %d mixtures, %d genes, %d cell types (%s)", ncol(pb_counts), nrow(pb_counts),
            length(types), paste(folds, collapse = ", ")))

# ---- Load METABRIC ------------------------------------------------------------------
mb <- readRDS(here("ref", "metabric_log2.rds"))
if (cfg$dev_mode) { set.seed(1); mb <- mb[, sort(sample(ncol(mb), 300))]; say("DEV: 300 random METABRIC tumours") }
common <- load_common_genes(cfg, required = TRUE)
methods <- c("nnls", "music", "cibersortx", "bayesprism")
est <- list()
for (m in methods) {
  f <- here(cfg$results_dir, sprintf("metabric_%s.csv", m))
  if (!file.exists(f)) { say(sprintf("  skipped %s: %s missing", m, f)); next }
  x <- rd(f); x <- x[intersect(rownames(x), colnames(mb)), , drop = FALSE]
  est[[m]] <- x[, types, drop = FALSE]
}
say(sprintf("METABRIC: %d tumours, %d genes; methods: %s", ncol(mb), nrow(mb), paste(names(est), collapse = ", ")))

# =====================================================================================
# A. Composition
# =====================================================================================
lin <- lineage_of(types)
by_lineage <- function(frac) sapply(split(types, lin), function(t) rowSums(frac[, t, drop = FALSE]))
sources <- c(list(`Pseudo-bulk truth (cells)` = truth_cell, `Pseudo-bulk truth (UMI)` = truth_umi),
             setNames(est, c(nnls = "NNLS", music = "MuSiC", cibersortx = "CIBERSORTx", bayesprism = "BayesPrism")[names(est)]))
lin_frac <- lapply(sources, by_lineage)
rng <- function(m) apply(m, 2, quantile, c(0.01, 0.99))
rng_cell <- rng(lin_frac[["Pseudo-bulk truth (cells)"]]); rng_umi <- rng(lin_frac[["Pseudo-bulk truth (UMI)"]])

comp <- do.call(rbind, lapply(names(lin_frac), function(s) {
  m <- lin_frac[[s]]; r <- if (s == "BayesPrism") rng_umi else rng_cell
  do.call(rbind, lapply(colnames(m), function(l) {
    v <- m[, l]
    data.frame(source = s, lineage = l, n = length(v), mean = mean(v), median = median(v),
               q10 = unname(quantile(v, 0.1)), q90 = unname(quantile(v, 0.9)),
               pct_outside_truth_range = if (grepl("^Pseudo", s)) NA else
                 100 * mean(v < r[1, l] | v > r[2, l]))
  }))
}))
write.csv(comp, file.path(out_dir, "composition_by_lineage.csv"), row.names = FALSE)
say("", "A. Mean fraction per lineage (pseudo-bulk truth vs METABRIC estimates):",
    paste0("  ", capture.output(print(round(xtabs(mean ~ lineage + source, comp), 3)))),
    "", "  % of METABRIC tumours outside the pseudo-bulk truth's 1-99% range (UMI truth for BayesPrism):",
    paste0("  ", capture.output(print(round(xtabs(pct_outside_truth_range ~ lineage + source,
                                                   comp[!grepl("^Pseudo", comp$source), ]), 1)))))

by_type <- data.frame(cell_type = types, lineage = lin,
                      pb_truth_cell = colMeans(truth_cell), pb_truth_umi = colMeans(truth_umi),
                      sapply(est, colMeans), row.names = NULL)
write.csv(by_type, file.path(out_dir, "composition_by_type.csv"), row.names = FALSE)

# Subtype mix: pseudo-bulk templates (by mixture) vs METABRIC (ER/HER2/PR status)
tmpl_sub <- pf$subtype[match(templates$template, pf$patient)]
cl <- read.delim(here("resources", "metabric_clinical.tsv"), stringsAsFactors = FALSE)
cl <- cl[cl$SAMPLE_ID %in% colnames(mb), ]
mb_sub <- with(cl, ifelse(HER2_STATUS == "Positive", "HER2+",
                   ifelse(ER_STATUS == "Positive", "ER+",
                   ifelse(ER_STATUS == "Negative" & PR_STATUS == "Negative", "TNBC", "other/unknown"))))
sub <- rbind(data.frame(dataset = "Pseudo-bulk templates (mixtures)", as.data.frame(prop.table(table(subtype = tmpl_sub)))),
             data.frame(dataset = "Wu patients", as.data.frame(prop.table(table(subtype = pf$subtype)))),
             data.frame(dataset = "METABRIC", as.data.frame(prop.table(table(subtype = mb_sub)))))
names(sub)[3] <- "share"
write.csv(sub, file.path(out_dir, "subtype_mix.csv"), row.names = FALSE)
say("", "Subtype mix (share):", paste0("  ", capture.output(print(round(xtabs(share ~ subtype + dataset, sub), 3)))))

long <- do.call(rbind, lapply(names(lin_frac), function(s) {
  m <- lin_frac[[s]]
  data.frame(source = s, lineage = rep(colnames(m), each = nrow(m)), fraction = as.vector(m))
}))
long$source <- factor(long$source, levels = names(lin_frac))
p_comp <- ggplot(long, aes(source, fraction, fill = grepl("^Pseudo", source))) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) + facet_wrap(~lineage, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(`TRUE` = "grey75", `FALSE` = "#d6604d"), guide = "none") +
  labs(x = NULL, y = "Fraction of the sample", title = "Cell-type make-up: pseudo-bulk truth vs METABRIC estimates") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
save_pdf(list(p_comp), file.path(out_dir, "plots", "composition_lineage.pdf"), width = 10, height = 9)

# =====================================================================================
# D. Marker genes across platforms
# =====================================================================================
mk <- read.csv(here(cfg$results_dir, "metabric_nnls_markers.csv"), stringsAsFactors = FALSE)
shared <- Reduce(intersect, list(common, rownames(pb_counts), rownames(mb)))
pb_log <- log2(t(t(pb_counts) / colSums(pb_counts)) * 1e6 + 1)[shared, ]
mb_log <- mb[shared, ]
pb_mean <- rowMeans(pb_log); mb_mean <- rowMeans(mb_log)
low_cut <- quantile(mb_mean, 0.25)
mk <- mk[mk$gene %in% shared, ]
say("", sprintf("D. %d shared genes; %d marker genes for %d types (NNLS markers, all 26 patients)",
                length(shared), length(unique(mk$gene)), length(unique(mk$cell_type))))

coherence <- function(X) {
  X <- X[apply(X, 1, sd) > 0, , drop = FALSE]
  if (nrow(X) < 3) return(NA)
  C <- suppressWarnings(cor(t(X), method = "spearman"))
  median(C[upper.tri(C)], na.rm = TRUE)
}
mp <- do.call(rbind, lapply(sort(unique(mk$cell_type)), function(t) {
  g <- unique(mk$gene[mk$cell_type == t])
  data.frame(cell_type = t, n_markers = length(g),
             low_on_array = mean(mb_mean[g] < low_cut),
             coherence_pb = coherence(pb_log[g, , drop = FALSE]),
             coherence_mb = coherence(mb_log[g, , drop = FALSE]))
}))
mp$coherence_drop <- mp$coherence_pb - mp$coherence_mb
mp$lineage <- lineage_of(mp$cell_type)

# Join agreement and accuracy
rank_f <- file.path(here(cfg$agreement_dir), "metabric_type_ranking.csv")
pair_f <- file.path(here(cfg$agreement_dir), "metabric_pairwise_per_type.csv")
acc_f  <- file.path(here(cfg$scores_dir), "pseudobulk_per_type.csv")
rk <- read.csv(rank_f, stringsAsFactors = FALSE)
mp$median_pair_r <- rk$median_pair_r[match(mp$cell_type, rk$cell_type)]
pw <- read.csv(pair_f, stringsAsFactors = FALSE)
pw <- pw[pw$status == "ok" & (pw$method_a == "cibersortx" | pw$method_b == "cibersortx"), ]
pw$other <- ifelse(pw$method_a == "cibersortx", pw$method_b, pw$method_a)
for (m in c("nnls", "music", "bayesprism")) {
  s <- pw[pw$other == m, ]
  mp[[paste0("agree_cbx_", m)]] <- s$r[match(mp$cell_type, s$cell_type)]
}
acc <- read.csv(acc_f, stringsAsFactors = FALSE)
acc <- acc[acc$is_primary & acc$status == "ok" & acc$method %in% methods, ]
mp$pb_accuracy_median <- sapply(mp$cell_type, function(t) median(acc$r[acc$cell_type == t], na.rm = TRUE))
mp$pb_accuracy_median[!is.finite(mp$pb_accuracy_median)] <- NA
write.csv(mp, file.path(out_dir, "marker_platform_by_type.csv"), row.names = FALSE)

gl <- rbind(
  data.frame(genes = "all shared", n = length(shared), t(spear(pb_mean, mb_mean))),
  data.frame(genes = "marker genes", n = length(unique(mk$gene)),
             t(spear(pb_mean[unique(mk$gene)], mb_mean[unique(mk$gene)]))))
gl$share_low_on_array <- c(mean(mb_mean < low_cut), mean(mb_mean[unique(mk$gene)] < low_cut))
write.csv(gl, file.path(out_dir, "gene_level_summary.csv"), row.names = FALSE)

tests <- list(
  c("coherence_mb", "median_pair_r"), c("coherence_drop", "median_pair_r"), c("low_on_array", "median_pair_r"),
  c("coherence_mb", "agree_cbx_nnls"), c("coherence_mb", "agree_cbx_music"), c("coherence_mb", "agree_cbx_bayesprism"),
  c("coherence_pb", "pb_accuracy_median"), c("coherence_mb", "pb_accuracy_median"), c("coherence_pb", "coherence_mb"))
lt <- do.call(rbind, lapply(tests, function(v) data.frame(x = v[1], y = v[2], t(spear(mp[[v[1]]], mp[[v[2]]])))))
write.csv(lt, file.path(out_dir, "link_tests.csv"), row.names = FALSE)

say("", "Gene means, pseudo-bulk vs METABRIC (Spearman):",
    paste0("  ", capture.output(print(gl, row.names = FALSE, digits = 3))),
    "", sprintf("Marker coherence, median over types: pseudo-bulk %.2f, METABRIC %.2f",
                median(mp$coherence_pb, na.rm = TRUE), median(mp$coherence_mb, na.rm = TRUE)),
    "", "Per type (sorted by METABRIC coherence):",
    paste0("  ", capture.output(print(mp[order(mp$coherence_mb), c("cell_type", "n_markers", "low_on_array",
      "coherence_pb", "coherence_mb", "median_pair_r", "pb_accuracy_median")], row.names = FALSE, digits = 2))),
    "", "Link tests (Spearman across cell types):",
    paste0("  ", capture.output(print(lt, row.names = FALSE, digits = 3))))

# Plots
p_coh <- ggplot(mp, aes(coherence_pb, coherence_mb, colour = lineage, label = cell_type)) +
  geom_abline(linetype = "dashed", colour = "grey60") + geom_point(size = 2) +
  geom_text(size = 2, vjust = -0.7, show.legend = FALSE) +
  labs(x = "Marker coherence in pseudo-bulk", y = "Marker coherence in METABRIC",
       title = "Do each cell type's marker genes still move together on the microarray?") +
  theme_bw(base_size = 9)
save_pdf(list(p_coh), file.path(out_dir, "plots", "marker_coherence.pdf"), width = 9, height = 7)

p_link <- ggplot(mp, aes(coherence_mb, median_pair_r, colour = lineage, label = cell_type)) +
  geom_point(size = 2) + geom_text(size = 2, vjust = -0.7, show.legend = FALSE) +
  labs(x = "Marker coherence in METABRIC", y = "Median agreement between methods (METABRIC)",
       title = "Marker coherence on the array vs method agreement") + theme_bw(base_size = 9)
save_pdf(list(p_link), file.path(out_dir, "plots", "coherence_vs_agreement.pdf"), width = 9, height = 7)

gm <- data.frame(pb = pb_mean, mb = mb_mean, marker = shared %in% mk$gene)
p_gm <- ggplot(gm[order(gm$marker), ], aes(pb, mb, colour = marker)) +
  geom_point(size = 0.3, alpha = 0.5) + geom_hline(yintercept = low_cut, linetype = "dashed") +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#b2182b"), name = "Marker gene") +
  labs(x = "Mean log2(CPM + 1), pseudo-bulk", y = "Mean log2, METABRIC",
       title = "Gene means across platforms (dashed: bottom 25% of METABRIC genes)") + theme_bw(base_size = 9)
save_pdf(list(p_gm), file.path(out_dir, "plots", "gene_means.pdf"), width = 7, height = 6)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
say("", sprintf("Done. Outputs in %s", out_dir))
