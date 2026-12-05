# scripts/ecotypes.R
# =============================================================================
# PURPOSE
#   Cluster METABRIC tumours into ecotypes from one method's cell-type fractions, as
#   Wu et al. 2021 did, and test the ecotypes' association with survival.
#
# CLUSTERING (Wu et al.'s code: Swarbricklab-code/BrCa_cell_atlas,
#             ecotypes/analyse_results.cibersortx.R; Methods "Tumor ecotype analysis")
#   1. fractions of the 1,980 tumours in resources/metabric_samples.txt (cell types x tumours)
#   2. each cell type z-scored across tumours (types with sd = 0, e.g. a type written as 0
#      for every tumour, cannot be z-scored: dropped and logged)
#   3. set.seed(123); cola::consensus_partition(top_n = all types, partition_method =
#      "skmeans" (cola default), max_k = 10, partition_repeat = 100, sample_by = "column",
#      scale_rows = FALSE)  -- exactly Wu's call; cola's top_value_method default (ATC) has no
#      effect with top_n = all types
#   4. ecotypes = classes at k = cfg$eco_k (9; Wu fixed k = 9 when comparing ecotypes between
#      methods). cola's suggest_best_k() is logged for information.
#   Ecotype numbers are cola's labels and are arbitrary: match them across methods with
#   scripts/compare_ecotypes.R, not by number.
#   Deviation: Wu used cola 1.2.0; we use the version in the decon env (logged).
#
# SURVIVAL (Wu: Kaplan-Meier + log-rank, survival package)
#   Endpoints: overall survival (OS_MONTHS, OS_event) and disease-specific survival
#   (DSS_MONTHS, DSS_event = died of disease); resources/metabric_clinical.tsv.
#   For each endpoint, full follow-up and censored at 5 years (Wu discuss 5-year survival):
#     - Kaplan-Meier per ecotype, log-rank test across all ecotypes
#     - Cox model, ecotype as a factor, reference = ecotype with the best 5-year OS;
#       unadjusted, and adjusted for age at diagnosis and ER status (complete cases, n logged)
#
# HOW TO RUN (repo root; ~10-30 min, use sbatch)
#   sbatch --export=ALL,DEV_MODE=FALSE,ARM=reproduction slurm/06_ecotypes.sbatch cibersortx_wu
#   sbatch --export=ALL,DEV_MODE=FALSE,ARM=comparison   slurm/06_ecotypes.sbatch bayesprism
#   <method> = the part after "metabric_" in results/<arm>/fractions/metabric_<method>.csv
#   Dev mode (default) reads ref/results_dev/<arm>/ and uses partition_repeat = 30
#   (with 10, some tumour pairs are never sampled together and cola stops on NA).
#
# OUTPUTS (results/<arm>/ecotypes/<method>/; dev: ref/results_dev/<arm>/ecotypes/<method>/)
#   ecotypes.csv             tumour, ecotype (k = 9), membership probabilities, silhouette
#   ecotype_summary.csv      per ecotype: n, PAM50 mix, events, 5-year OS/DSS (KM)
#   ecotype_celltype_z.csv   mean z-scored fraction of each cell type per ecotype (Wu Fig. 8a)
#   survival_logrank.csv     log-rank chi-square and p per endpoint (full / 5-year)
#   survival_cox.csv         hazard ratios per ecotype vs reference, unadjusted and adjusted
#   plots/km_<endpoint>.pdf  Kaplan-Meier curves; plots/celltype_z_heatmap.pdf
#   ecotypes_log.txt, sessionInfo.txt; ref/ecotypes[_dev]/<arm>_<method>_cola.rds (cola object)
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(cola)
  library(survival)
  library(ggplot2)
})
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

method <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(method)) stop("usage: Rscript scripts/ecotypes.R <method>  (metabric_<method>.csv)")
k_eco    <- cfg$eco_k
n_repeat <- if (cfg$dev_mode) 30 else cfg$eco_partition_repeat   # < ~25 leaves never-co-sampled tumour pairs (NA consensus)
n_cores  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
arm_root <- if (cfg$dev_mode) cfg$results_dir else dirname(cfg$results_dir)
out_dir  <- here(arm_root, "ecotypes", method)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
obj_dir  <- here(if (cfg$dev_mode) "ref/ecotypes_dev" else "ref/ecotypes")
dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)
say <- make_logger(file.path(out_dir, "ecotypes_log.txt"))

say(sprintf("ecotypes.R | method: %s | %s | cola %s | %d cores", method, format(Sys.time()),
            packageVersion("cola"), n_cores),
    cfg$arm_line,
    sprintf("Settings: k = %d, max_k = %d, partition_repeat = %d, seed = %d, skmeans, rows z-scored",
            k_eco, cfg$eco_max_k, n_repeat, cfg$eco_seed))

# ---- 1. Fractions ------------------------------------------------------------
f <- here(cfg$results_dir, sprintf("metabric_%s.csv", method))
if (!file.exists(f)) stop("not found: ", f)
X <- read_fractions(f)
samples <- readLines(here("resources", "metabric_samples.txt"))
X <- align_rows(X, samples, basename(f))
check_fractions(X, basename(f), say)
say(sprintf("Input: %s, %d tumours x %d cell types", f, nrow(X), ncol(X)))

# ---- 2. z-score each cell type across tumours ---------------------------------
sds <- apply(X, 2, sd)
if (any(sds == 0))
  say(sprintf("Dropped (constant across tumours, cannot be z-scored): %s",
              paste(colnames(X)[sds == 0], collapse = "; ")))
Z <- t(scale(X[, sds > 0, drop = FALSE]))          # cell types x tumours
say(sprintf("Clustering on %d cell types", nrow(Z)))

# ---- 3. Consensus clustering (Wu's call) ---------------------------------------
cp_args <- list(Z, top_n = nrow(Z), partition_method = "skmeans", max_k = cfg$eco_max_k,
                partition_repeat = n_repeat, sample_by = "column", scale_rows = FALSE)
cores_arg <- intersect(c("cores", "mc.cores"), names(formals(cola::consensus_partition)))[1]
if (!is.na(cores_arg)) cp_args[[cores_arg]] <- n_cores
set.seed(cfg$eco_seed)
t0 <- Sys.time()
cp <- do.call(cola::consensus_partition, cp_args)
saveRDS(cp, file.path(obj_dir, sprintf("%s_%s_cola.rds", cfg$arm, method)))
best <- suppressWarnings(suggest_best_k(cp))
say(sprintf("consensus_partition: %.1f min; cola suggest_best_k = %s (we use k = %d, as Wu)",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(best, collapse = " "), k_eco))
st <- get_stats(cp)
say("cola statistics per k (1-PAC, mean silhouette, concordance):",
    paste0("  ", capture.output(print(round(st[, intersect(c("1-PAC", "mean_silhouette", "concordance"),
                                                             colnames(st))], 3)))))

cls <- get_classes(cp, k = k_eco)
mem <- get_membership(cp, k = k_eco)
eco <- data.frame(sample = colnames(Z), ecotype = paste0("E", cls$class),
                  silhouette = cls$silhouette, entropy = cls$entropy,
                  setNames(as.data.frame(mem), paste0("p_E", seq_len(ncol(mem)))),
                  check.names = FALSE)
eco$ecotype <- factor(eco$ecotype, levels = paste0("E", sort(unique(cls$class))))
write.csv(eco, file.path(out_dir, "ecotypes.csv"), row.names = FALSE)

# ---- 4. Ecotype profiles --------------------------------------------------------
zmean <- t(sapply(levels(eco$ecotype), function(e) rowMeans(Z[, eco$ecotype == e, drop = FALSE])))
write.csv(data.frame(ecotype = rownames(zmean), zmean, check.names = FALSE),
          file.path(out_dir, "ecotype_celltype_z.csv"), row.names = FALSE)
hm <- data.frame(ecotype = rep(rownames(zmean), ncol(zmean)),
                 cell_type = rep(colnames(zmean), each = nrow(zmean)), z = as.vector(zmean))
hm$cell_type <- factor(hm$cell_type, levels = colnames(zmean)[hclust(dist(t(zmean)))$order])
p <- ggplot(hm, aes(ecotype, cell_type, fill = pmax(pmin(z, 1.5), -1.5))) + geom_tile() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", name = "mean z") +
  labs(title = sprintf("%s (%s arm): mean z-scored fraction per ecotype", method, cfg$arm), x = NULL, y = NULL) +
  theme_minimal(base_size = 9)
save_pdf(list(p), file.path(out_dir, "plots", "celltype_z_heatmap.pdf"), width = 7, height = 9)

# ---- 5. Survival ---------------------------------------------------------------
cl <- read.delim(here("resources", "metabric_clinical.tsv"), stringsAsFactors = FALSE)
cl <- cl[match(eco$sample, cl$SAMPLE_ID), ]
stopifnot(identical(cl$SAMPLE_ID, eco$sample))
d <- data.frame(eco, pam50 = cl$CLAUDIN_SUBTYPE, age = cl$AGE_AT_DIAGNOSIS,
                er = cl$ER_STATUS, OS_time = cl$OS_MONTHS, OS_event = cl$OS_event,
                DSS_time = cl$DSS_MONTHS, DSS_event = cl$DSS_event, check.names = FALSE)
cap5 <- function(time, event) list(time = pmin(time, 60), event = ifelse(time > 60, 0, event))
km5  <- function(time, event, g) {       # 5-year KM survival per group
  s <- summary(survfit(Surv(time, event) ~ g), times = 60, extend = TRUE)
  setNames(s$surv, sub("^g=", "", s$strata))
}

summ <- data.frame(ecotype = levels(eco$ecotype), n = as.vector(table(d$ecotype)))
pam <- table(d$ecotype, d$pam50)
for (p50 in colnames(pam)) summ[[paste0("pam50_", p50)]] <- as.vector(pam[, p50])
for (ep in c("OS", "DSS")) {
  summ[[paste0(ep, "_events")]] <- as.vector(tapply(d[[paste0(ep, "_event")]], d$ecotype, sum, na.rm = TRUE))
  summ[[paste0(ep, "_5yr")]]    <- round(km5(d[[paste0(ep, "_time")]], d[[paste0(ep, "_event")]], d$ecotype)[summ$ecotype], 3)
}
write.csv(summ, file.path(out_dir, "ecotype_summary.csv"), row.names = FALSE)
say("", "Ecotypes (n, PAM50, events, 5-year KM survival):", paste0("  ", capture.output(print(summ, row.names = FALSE))))

ref_eco <- summ$ecotype[which.max(summ$OS_5yr)]
d$ecotype_ref <- relevel(d$ecotype, ref = ref_eco)
say(sprintf("Cox reference ecotype: %s (best 5-year OS)", ref_eco))

lr <- list(); cx <- list(); km_plots <- list()
cols <- setNames(hcl.colors(nlevels(d$ecotype), "Dark 3"), levels(d$ecotype))
for (ep in c("OS", "DSS")) for (horizon in c("full", "5yr")) {
  tt <- d[[paste0(ep, "_time")]]; ev <- d[[paste0(ep, "_event")]]
  if (horizon == "5yr") { c5 <- cap5(tt, ev); tt <- c5$time; ev <- c5$event }
  ok <- !is.na(tt) & !is.na(ev)
  sd_ <- survdiff(Surv(tt[ok], ev[ok]) ~ d$ecotype[ok])
  lr[[length(lr) + 1]] <- data.frame(endpoint = ep, horizon = horizon, n = sum(ok), events = sum(ev[ok]),
                                     chisq = unname(sd_$chisq), df = length(sd_$n) - 1,
                                     p = pchisq(sd_$chisq, length(sd_$n) - 1, lower.tail = FALSE))
  for (adj in c("unadjusted", "age + ER")) {
    dd <- data.frame(tt, ev, eco = d$ecotype_ref, age = d$age, er = d$er)[ok, ]
    fml <- if (adj == "unadjusted") Surv(tt, ev) ~ eco else Surv(tt, ev) ~ eco + age + er
    dd <- dd[complete.cases(dd[, all.vars(fml)[-(1:2)], drop = FALSE]), ]
    fit <- coxph(fml, data = dd)
    s <- summary(fit)$conf.int; pv <- summary(fit)$coefficients[, "Pr(>|z|)"]
    rows <- grep("^eco", rownames(s))
    cx[[length(cx) + 1]] <- data.frame(endpoint = ep, horizon = horizon, model = adj, n = nrow(dd),
      ecotype = sub("^eco", "", rownames(s)[rows]), reference = ref_eco,
      HR = s[rows, "exp(coef)"], lower95 = s[rows, "lower .95"], upper95 = s[rows, "upper .95"], p = pv[rows])
  }
  if (horizon == "full") km_plots[[ep]] <- list(fit = survfit(Surv(tt[ok], ev[ok]) ~ d$ecotype[ok]),
                                                p = tail(lr, 1)[[1]]$p)
}
lr <- do.call(rbind, lr); cx <- do.call(rbind, cx)
write.csv(lr, file.path(out_dir, "survival_logrank.csv"), row.names = FALSE)
write.csv(cx, file.path(out_dir, "survival_cox.csv"), row.names = FALSE)
say("", "Log-rank tests across ecotypes:", paste0("  ", capture.output(print(lr, row.names = FALSE, digits = 3))),
    "", "Cox hazard ratios (OS, full follow-up):",
    paste0("  ", capture.output(print(cx[cx$endpoint == "OS" & cx$horizon == "full", c("model", "n", "ecotype", "HR", "lower95", "upper95", "p")],
                                      row.names = FALSE, digits = 3))))

for (ep in names(km_plots)) {
  pdf(file.path(out_dir, "plots", sprintf("km_%s.pdf", ep)), width = 7, height = 5.5)
  plot(km_plots[[ep]]$fit, col = cols, lwd = 1.6, xlab = "Months", ylab = sprintf("%s probability", ep),
       main = sprintf("%s, %s arm: %s by ecotype (log-rank p = %.2g)", method, cfg$arm, ep, km_plots[[ep]]$p),
       cex.main = 0.9)
  abline(v = 60, lty = 3, col = "grey50")
  legend("bottomleft", legend = sprintf("%s (n=%d)", names(cols), summ$n), col = cols, lwd = 1.6, cex = 0.75, bty = "n")
  dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
say("", sprintf("Done. Outputs in %s", out_dir))
