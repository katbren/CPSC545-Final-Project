# scripts/compare_ecotypes.R
# =============================================================================
# PURPOSE
#   Do the ecotypes change when the deconvolution method changes? Compares the
#   ecotypes written by scripts/ecotypes.R for every method in both arms.
#
# WHAT IT DOES
#   Runs: every results/<arm>/ecotypes/<method>/ecotypes.csv found (dev: ref/results_dev/...),
#   named "<arm>:<method>". Reference = reproduction:cibersortx_wu (our reproduction of Wu).
#   1. Adjusted Rand index (ARI) between every pair of runs (mclust::adjustedRandIndex).
#   2. Each run vs the reference: ecotypes matched one-to-one by largest tumour overlap
#      (Hungarian assignment, clue::solve_LSAP; Wu matched ecotypes between methods by
#      largest tumour overlap). Reported: % of tumours in the matched ecotype, and per
#      reference ecotype the Jaccard overlap with its match.
#   3. Survival summary: log-rank chi-square/p per run and endpoint (from survival_logrank.csv),
#      and each run's 5-year OS per ecotype, ordered by the matched reference ecotype.
#
# HOW TO RUN (seconds; login node is fine, or any sbatch)
#   DEV_MODE=FALSE scripts/rscript.sh scripts/compare_ecotypes.R
#   Re-run whenever an ecotype run is added or changed.
#
# OUTPUTS (results/ecotype_comparison/; dev: ref/results_dev/ecotype_comparison/)
#   ari_matrix.csv                 ARI between all runs
#   matched_vs_reference.csv       per run: ARI and % agreement with the reference after matching
#   matched_ecotypes.csv           per run x reference ecotype: matched ecotype, sizes, Jaccard, 5-year OS
#   survival_logrank_all.csv       log-rank results of every run
#   plots/ari_heatmap.pdf, compare_ecotypes_log.txt, sessionInfo.txt
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(mclust)
  library(clue)
  library(ggplot2)
})
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

root    <- if (cfg$dev_mode) "ref/results_dev" else "results"
out_dir <- here(root, "ecotype_comparison")
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
say <- make_logger(file.path(out_dir, "compare_ecotypes_log.txt"))
ref_run <- "reproduction:cibersortx_wu"

files <- Sys.glob(here(root, "*", "ecotypes", "*", "ecotypes.csv"))
runs  <- setNames(files, sprintf("%s:%s", basename(dirname(dirname(dirname(files)))), basename(dirname(files))))
say(sprintf("compare_ecotypes.R | %s | %s", format(Sys.time()), if (cfg$dev_mode) "DEV MODE" else "FULL RUN"),
    sprintf("Runs found (%d): %s", length(runs), paste(names(runs), collapse = ", ")))
if (!ref_run %in% names(runs)) stop("reference run ", ref_run, " not found")

eco <- lapply(runs, function(f) { d <- read.csv(f, stringsAsFactors = FALSE); setNames(d$ecotype, d$sample) })
ids <- names(eco[[ref_run]])
for (r in names(eco)) {
  if (!setequal(names(eco[[r]]), ids)) stop(r, ": tumours differ from the reference")
  eco[[r]] <- eco[[r]][ids]
}

# ---- 1. ARI between all runs ----------------------------------------------------
ord <- c(ref_run, setdiff(sort(names(eco)), ref_run))
ari <- outer(ord, ord, Vectorize(function(a, b) adjustedRandIndex(eco[[a]], eco[[b]])))
dimnames(ari) <- list(ord, ord)
write.csv(round(ari, 4), file.path(out_dir, "ari_matrix.csv"))
say("", "ARI between runs:", paste0("  ", capture.output(print(round(ari, 2)))))

hm <- data.frame(a = factor(rep(ord, length(ord)), levels = ord),
                 b = factor(rep(ord, each = length(ord)), levels = rev(ord)), ari = as.vector(ari))
p <- ggplot(hm, aes(a, b, fill = ari)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", ari)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "#2166ac", limits = c(0, 1), name = "ARI") +
  labs(x = NULL, y = NULL, title = "Ecotype agreement between methods (adjusted Rand index)") +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf(list(p), file.path(out_dir, "plots", "ari_heatmap.pdf"), width = 8, height = 7)

# ---- 2. Match each run's ecotypes to the reference -------------------------------
summ_file <- function(r) {
  parts <- strsplit(r, ":", fixed = TRUE)[[1]]
  read.csv(here(root, parts[1], "ecotypes", parts[2], "ecotype_summary.csv"), stringsAsFactors = FALSE)
}
ref_lv <- sort(unique(eco[[ref_run]]))
ref_summ <- summ_file(ref_run)
matched <- list(); overall <- list()
for (r in ord) {
  tab <- table(factor(eco[[ref_run]], levels = ref_lv), eco[[r]])
  # Hungarian: maximise total overlap (pad to square if a run has a different number of ecotypes)
  m <- matrix(0, max(dim(tab)), max(dim(tab))); m[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
  asg <- as.vector(solve_LSAP(m, maximum = TRUE))[seq_len(nrow(tab))]
  match_lab <- ifelse(asg <= ncol(tab), colnames(tab)[pmin(asg, ncol(tab))], NA)
  agree <- sum(sapply(seq_len(nrow(tab)), function(i) if (is.na(match_lab[i])) 0 else tab[i, match_lab[i]]))
  s <- summ_file(r)
  for (i in seq_len(nrow(tab))) {
    a <- eco[[ref_run]] == ref_lv[i]; b <- if (is.na(match_lab[i])) rep(FALSE, length(a)) else eco[[r]] == match_lab[i]
    matched[[length(matched) + 1]] <- data.frame(run = r, reference_ecotype = ref_lv[i], matched_ecotype = match_lab[i],
      n_reference = sum(a), n_matched = sum(b), overlap = sum(a & b), jaccard = sum(a & b) / sum(a | b),
      OS_5yr_reference = ref_summ$OS_5yr[match(ref_lv[i], ref_summ$ecotype)],
      OS_5yr_matched = if (is.na(match_lab[i])) NA else s$OS_5yr[match(match_lab[i], s$ecotype)])
  }
  overall[[r]] <- data.frame(run = r, n_ecotypes = ncol(tab), ARI = ari[ref_run, r],
                             pct_tumours_in_matched_ecotype = 100 * agree / length(ids))
}
matched <- do.call(rbind, matched); overall <- do.call(rbind, overall)
write.csv(matched, file.path(out_dir, "matched_ecotypes.csv"), row.names = FALSE)
write.csv(overall, file.path(out_dir, "matched_vs_reference.csv"), row.names = FALSE)
say("", sprintf("Each run vs the reference (%s), ecotypes matched by largest overlap:", ref_run),
    paste0("  ", capture.output(print(overall, row.names = FALSE, digits = 3))),
    "", "Jaccard overlap of each reference ecotype with its match (rows = reference ecotype):",
    paste0("  ", capture.output(print(round(xtabs(jaccard ~ reference_ecotype + run, matched), 2)))))

# ---- 3. Survival summary ----------------------------------------------------------
lr <- do.call(rbind, lapply(ord, function(r) {
  parts <- strsplit(r, ":", fixed = TRUE)[[1]]
  d <- read.csv(here(root, parts[1], "ecotypes", parts[2], "survival_logrank.csv"))
  cbind(run = r, d)
}))
write.csv(lr, file.path(out_dir, "survival_logrank_all.csv"), row.names = FALSE)
say("", "Log-rank across ecotypes (OS and DSS, full follow-up and 5-year):",
    paste0("  ", capture.output(print(lr[, c("run", "endpoint", "horizon", "n", "chisq", "p")], row.names = FALSE, digits = 3))))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
say("", sprintf("Done. Outputs in %s", out_dir))
