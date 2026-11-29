# scripts/simulate_pseudobulk.R
# =============================================================================
# PURPOSE
#   Build simulated ("pseudo-bulk") tumour samples with KNOWN cell-type fractions,
#   by adding up the raw counts of real single cells from Wu et al. 2021.
#   Real bulk data (METABRIC) has no answer key; these mixtures do, so we can
#   score how accurately each deconvolution method (NNLS, MuSiC, CIBERSORTx,
#   BayesPrism) recovers the true fractions.
#
# DESIGN (adapted from Hu & Chikina 2024, "heterogeneous" pseudo-bulk)
#   - The 26 patients are split into folds, balanced across ER+/HER2+/TNBC.
#   - Fold k's mixtures use cells ONLY from fold k's patients ("test" patients).
#     The REFERENCE used to deconvolve fold k must be built from the OTHER folds'
#     patients only; otherwise the method has already "seen" the test cells.
#   - Each sample copies the cell-type makeup of one test patient (the "template")
#     with random variation, and takes all cells of a given type from ONE donor
#     patient, so samples carry realistic patient-to-patient differences.
#   - Differs from Hu & Chikina in one way: fractions vary around a real patient's
#     makeup (Dirichlet) instead of beta distributions fitted per cell type.
#     State this in the report's methods.
#   - Rare cell types ("Option B"): a type may appear in fold k's samples ONLY if
#       test side:     >= 1 fold-k TEST patient has >= min_donor_cells cells of it, AND
#       training side: >= cfg$ref_min_patients fold-k TRAINING patients (all patients
#                      not in fold k) each have >= min_donor_cells cells of it.
#     The training side is the same rule deconv_utils.R uses to build every reference,
#     so no fold is scored on a type its reference cannot contain. A self-check
#     enforces this before saving; the report lists the excluded types.
#
# ANALYSIS ARMS (cfg$arm in config.R; ARM environment variable)
#   comparison (default)  ref_min_patients = 2   output: ref/pseudobulk_comparison[_dev]/
#   reproduction          ref_min_patients = 1   output: ref/pseudobulk_reproduction[_dev]/
#   Fold assignment is identical in both arms.
#
# BEFORE RUNNING
#   1. The conda environment is set up (see README) and activated:
#        conda activate decon
#   2. scripts/build_scRNA_ref.R has been run, so ref/wu_sc_raw.rds exists.
#   3. You are on an interactive/compute node, not the HPC login node.
#
# HOW TO RUN (always from the repository root folder)
#   Step 1 - quick test (dev_mode = TRUE in scripts/config.R, the default):
#        Rscript scripts/simulate_pseudobulk.R
#      Makes 5 tiny samples per fold in ref/pseudobulk_<arm>_dev/. Check it finishes
#      with "Done." and no error.
#   Step 2 - full run: DEV_MODE=FALSE Rscript scripts/simulate_pseudobulk.R
#      Writes 100 samples x 5 folds to ref/pseudobulk_<arm>/.
#      Loading the full counts matrix needs a few GB of memory.
#   Other arm: ARM=reproduction Rscript scripts/simulate_pseudobulk.R
#
# OUTPUTS (for each fold k, in cfg$out_dir)
#   patient_folds.csv          which patient is in which fold (read this first)
#   foldk_bulk.rds             genes x samples matrix of summed raw counts, ALL genes
#                              (subset to resources/genes_common.txt at the deconvolution step)
#   foldk_truth_cellfrac.csv   samples x cell types: true fraction of CELLS
#   foldk_truth_umifrac.csv    samples x cell types: true fraction of UMIs (reads).
#                              Use this one to score BayesPrism, which estimates
#                              read proportions rather than cell proportions.
#   foldk_sample_log.csv       which test patient each sample was templated on
#   sessionInfo.txt            R and package versions used (for reproducibility)
#   simulation_report.md       readable summary: arm, settings, folds, types never testable,
#                              per-fold types excluded because training patients cannot supply
#                              them, and a reference-gap check (always empty)
#
# IF IT STOPS WITH AN ERROR
#   The script checks its own output (section 5). An error from stopifnot() means
#   a check failed and nothing for that fold was saved; the message says which.
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)   # sparse count matrices
  library(here)     # file paths relative to the repo root, wherever R is started
})
source(here("scripts", "config.R"))
set.seed(cfg$seed)  # same seed -> same folds and same samples every run

# ---- 1. Load the single-cell data and apply the cell-type decisions ----------
sc     <- readRDS(here(cfg$sc_rds))
counts <- sc$counts                       # genes x cells, raw UMI counts
meta   <- sc$meta                         # one row per cell
stopifnot(identical(colnames(counts), rownames(meta)))   # cells line up

# Merge and drop labels as set in config.R (both empty until decided)
label <- as.character(meta[[cfg$label_col]])

# Catch typos in config.R: a misspelled label would otherwise be silently ignored.
bad_merge <- setdiff(names(cfg$merge_map), label)
if (length(bad_merge)) cat("Unknown merge_map labels:", paste(bad_merge, collapse = ", "), "\n")
stopifnot(
  "merge_map must be a NAMED vector (names = old label, values = new label)" =
    length(cfg$merge_map) == 0 || !is.null(names(cfg$merge_map)),
  "merge_map names a label that is not in the data (typo? see above)" = length(bad_merge) == 0
)

to_merge <- label %in% names(cfg$merge_map)
label[to_merge] <- unname(cfg$merge_map[label[to_merge]])

# drop_types may name original or merged labels, so check after merging
bad_drop <- setdiff(cfg$drop_types, label)
if (length(bad_drop)) cat("Unknown drop_types labels:", paste(bad_drop, collapse = ", "), "\n")
stopifnot("drop_types names a label that is not in the data (typo? see above)" = length(bad_drop) == 0)
keep <- !(label %in% cfg$drop_types)

counts       <- counts[, keep]
meta         <- meta[keep, , drop = FALSE]
meta$label   <- label[keep]
meta$patient <- as.character(meta[[cfg$patient_col]])
meta$subtype <- as.character(meta[[cfg$subtype_col]])

cell_types <- sort(unique(meta$label))
cat("Cells:", ncol(counts), "| cell types:", length(cell_types),
    "| patients:", length(unique(meta$patient)),
    if (cfg$dev_mode) "| DEV MODE (small test run)" else "| FULL RUN", "\n")

# ---- 2. Split patients into folds, balanced across subtypes -----------------
# Patients are sorted by subtype (random order within each subtype) and dealt
# into folds 1,2,3,...,k,1,2,... like cards, so each fold gets a mix of subtypes.
pts <- unique(meta[, c("patient", "subtype")])
stopifnot(!any(duplicated(pts$patient)))           # each patient has exactly one subtype
ord <- order(pts$subtype, runif(nrow(pts)))
pts$fold <- NA_integer_
pts$fold[ord] <- rep_len(seq_len(cfg$n_folds), nrow(pts))
cat("\nPatients per subtype (rows) and fold (columns):\n")
print(table(pts$subtype, pts$fold))

dir.create(here(cfg$out_dir), recursive = TRUE, showWarnings = FALSE)
write.csv(pts, here(cfg$out_dir, "patient_folds.csv"), row.names = FALSE)

# ---- 3. Precompute lookups used by every simulated sample -------------------
type_factor     <- factor(meta$label, levels = cell_types)
n_by_patient    <- unclass(table(meta$patient, type_factor))  # patients x types: number of cells
prop_by_patient <- n_by_patient / rowSums(n_by_patient)       # patients x types: proportions
cell_umis       <- Matrix::colSums(counts)                     # total UMIs in each cell
# Row indices of the cells for each patient + type combination, e.g. "CID3586||B cells Naive"
idx_by <- split(seq_len(nrow(meta)), paste(meta$patient, meta$label, sep = "||"))

# One random draw from a Dirichlet distribution (random fractions that sum to 1)
rdirichlet1 <- function(alpha) {
  g <- rgamma(length(alpha), shape = alpha)
  g / sum(g)
}
# Pick one element at random. (Safer than sample(x, 1), which misbehaves when x has length 1.)
pick1 <- function(x) x[sample.int(length(x), 1)]

# ---- 4. Simulate ONE pseudo-bulk sample from a fold's test patients ---------
simulate_one <- function(test_patients, train_patients) {
  # Option B: >= 1 test patient can donate the type AND >= ref_min_patients training
  # patients can supply it to the reference (all with >= min_donor_cells cells).
  donor_ok  <- n_by_patient[test_patients, , drop = FALSE] >= cfg$min_donor_cells
  train_ok  <- colSums(n_by_patient[train_patients, , drop = FALSE] >= cfg$min_donor_cells) >=
               cfg$ref_min_patients
  available <- colSums(donor_ok) > 0 & train_ok

  # (a) Fractions: start from one test patient's makeup, add random variation
  template <- pick1(test_patients)
  p <- prop_by_patient[template, ]
  p[!available] <- 0
  pos <- p > 0
  frac <- setNames(numeric(length(cell_types)), cell_types)
  frac[pos] <- rdirichlet1(cfg$dirichlet_alpha * p[pos] / sum(p[pos]))

  # (b) Convert fractions to whole numbers of cells that add up to cells_per_sample
  n_cells <- setNames(as.vector(rmultinom(1, cfg$cells_per_sample, frac)), cell_types)

  # (c) For each type, take all its cells from ONE donor patient (heterogeneous design).
  #     Sample with replacement only if the donor has fewer cells than needed.
  chosen <- integer(0)
  for (ct in cell_types[n_cells > 0]) {
    donor <- pick1(test_patients[donor_ok[, ct]])
    pool  <- idx_by[[paste(donor, ct, sep = "||")]]
    take  <- sample.int(length(pool), n_cells[[ct]], replace = length(pool) < n_cells[[ct]])
    chosen <- c(chosen, pool[take])
  }

  # (d) Add up the chosen cells' raw counts -> one bulk expression profile
  bulk <- Matrix::rowSums(counts[, chosen, drop = FALSE])

  # (e) The answer key: fraction of cells and fraction of UMIs from each type
  umi_by_type <- tapply(cell_umis[chosen], type_factor[chosen], sum)
  umi_by_type[is.na(umi_by_type)] <- 0

  list(bulk      = bulk,
       cell_frac = n_cells / sum(n_cells),
       umi_frac  = umi_by_type / sum(umi_by_type),
       total_umi = sum(cell_umis[chosen]),
       donors    = unique(meta$patient[chosen]),
       template  = template)
}

# ---- 5. Run every fold, check the results, and save -------------------------
fold_info <- vector("list", cfg$n_folds)   # kept for the report in section 6
for (k in seq_len(cfg$n_folds)) {
  test_patients  <- pts$patient[pts$fold == k]
  train_patients <- pts$patient[pts$fold != k]
  sims <- lapply(seq_len(cfg$n_samples_per_fold), function(i) simulate_one(test_patients, train_patients))
  ids  <- sprintf("fold%d_s%03d", k, seq_along(sims))

  bulk      <- do.call(cbind, lapply(sims, `[[`, "bulk"))       # genes x samples
  cell_frac <- do.call(rbind, lapply(sims, `[[`, "cell_frac"))  # samples x types
  umi_frac  <- do.call(rbind, lapply(sims, `[[`, "umi_frac"))   # samples x types
  dimnames(bulk)      <- list(rownames(counts), ids)
  rownames(cell_frac) <- ids
  rownames(umi_frac)  <- ids

  # test_ok: >= 1 test patient can donate; train_ok: >= ref_min_patients training patients
  # can supply the reference; available: both (Option B); present: drawn in some sample.
  test_ok   <- colSums(n_by_patient[test_patients,  , drop = FALSE] >= cfg$min_donor_cells) > 0
  train_ok  <- colSums(n_by_patient[train_patients, , drop = FALSE] >= cfg$min_donor_cells) >=
               cfg$ref_min_patients
  available <- test_ok & train_ok
  present   <- colSums(cell_frac) > 0

  # Self-checks. If any fails, R stops here and nothing for this fold is saved.
  stopifnot(
    all(abs(rowSums(cell_frac) - 1) < 1e-9),                               # cell fractions sum to 1
    all(abs(rowSums(umi_frac)  - 1) < 1e-9),                               # UMI fractions sum to 1
    all(abs(colSums(bulk) - sapply(sims, `[[`, "total_umi")) < 1e-6),      # counts add up exactly
    all(unlist(lapply(sims, `[[`, "donors")) %in% test_patients),          # no cells from training patients
    "a type in this fold's samples is missing from its training reference (Option B)" =
      all(train_ok[present])
  )

  saveRDS(bulk, here(cfg$out_dir, sprintf("fold%d_bulk.rds", k)))
  write.csv(cell_frac, here(cfg$out_dir, sprintf("fold%d_truth_cellfrac.csv", k)))
  write.csv(umi_frac,  here(cfg$out_dir, sprintf("fold%d_truth_umifrac.csv", k)))
  write.csv(data.frame(sample = ids, template = sapply(sims, `[[`, "template")),
            here(cfg$out_dir, sprintf("fold%d_sample_log.csv", k)), row.names = FALSE)

  # Available but not present = sampling chance (few samples / template lacked it).
  fold_info[[k]] <- list(patients = test_patients, test_ok = test_ok, train_ok = train_ok,
                         available = available, present = present)
  cat(sprintf("Fold %d: %d test patients (%s), %d samples, %d cell types available, %d present in samples\n",
              k, length(test_patients), paste(test_patients, collapse = ", "),
              length(ids), sum(available), sum(present)))
}

writeLines(capture.output(sessionInfo()), here(cfg$out_dir, "sessionInfo.txt"))

# ---- 6. Write a readable report of this run ---------------------------------
md_table <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", strrep("---|", ncol(df))),
    apply(df, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
}

supply_ok    <- n_by_patient >= cfg$min_donor_cells   # patients x types: can supply the type
pts_per_type <- colSums(supply_ok)
fold_names   <- paste("Fold", seq_len(cfg$n_folds))

# Per type and fold: "+" present, "s" available but not drawn, "R" excluded by Option B
# (a test patient could donate it, but too few training patients can), "X" no test donor
status <- sapply(fold_info, function(fi)
  ifelse(fi$present, "+", ifelse(fi$available, "s", ifelse(fi$test_ok, "R", "X"))))
colnames(status) <- fold_names
# Reference gap: folds where the type IS in the samples but missing from the reference.
# Always empty under Option B (enforced by the self-check in section 5); shown as proof.
ref_gap <- sapply(cell_types, function(ct)
  paste(which(sapply(fold_info, function(fi) fi$present[[ct]] && !fi$train_ok[[ct]])), collapse = ", "))
never_testable <- cell_types[!Reduce(`|`, lapply(fold_info, `[[`, "available"))]

sub_tab <- as.data.frame.matrix(table(pts$subtype, pts$fold))
names(sub_tab) <- fold_names
sub_tab <- cbind(Subtype = rownames(sub_tab), sub_tab)

fold_tab <- data.frame(
  Fold              = seq_len(cfg$n_folds),
  `Test patients`   = sapply(fold_info, function(fi) paste(fi$patients, collapse = ", ")),
  Subtypes          = sapply(seq_len(cfg$n_folds), function(k) {
                        tb <- table(pts$subtype[pts$fold == k]); paste(names(tb), tb, collapse = ", ") }),
  Samples           = cfg$n_samples_per_fold,
  `Types available` = sapply(fold_info, function(fi) sum(fi$available)),
  `Types present`   = sapply(fold_info, function(fi) sum(fi$present)),
  `Excluded: training can't supply` = sapply(fold_info, function(fi) {
                        x <- names(which(fi$test_ok & !fi$train_ok))
                        if (length(x)) paste(x, collapse = ", ") else "none" }),
  check.names = FALSE)

miss <- data.frame(`Cell type` = cell_types, `Patients that can supply` = pts_per_type,
                   status, `Reference gap (folds)` = ref_gap, check.names = FALSE)
miss <- miss[apply(status != "+", 1, any) | ref_gap != "", ]
miss <- miss[order(miss[[2]], miss[[1]]), ]

settings <- data.frame(
  Setting = c("arm", "ref_min_patients", "label_col", "merge_map", "drop_types", "n_folds",
              "n_samples_per_fold", "cells_per_sample", "min_donor_cells", "dirichlet_alpha",
              "seed", "out_dir"),
  Value   = c(cfg$arm, cfg$ref_min_patients, cfg$label_col,
              if (length(cfg$merge_map)) paste(names(cfg$merge_map), "->", cfg$merge_map, collapse = "; ") else "(none)",
              if (length(cfg$drop_types)) paste(cfg$drop_types, collapse = "; ") else "(none)",
              cfg$n_folds, cfg$n_samples_per_fold, cfg$cells_per_sample,
              cfg$min_donor_cells, cfg$dirichlet_alpha, cfg$seed, cfg$out_dir))

report <- c(
  "# Pseudo-bulk simulation report", "",
  sprintf("Generated %s by `scripts/simulate_pseudobulk.R`. Mode: **%s**.",
          format(Sys.time(), "%Y-%m-%d %H:%M"), if (cfg$dev_mode) "DEV (small test run)" else "FULL"), "",
  sprintf("**%s**", cfg$arm_line), "",
  sprintf("Input: %d cells, %d cell types (`%s`), %d patients.",
          ncol(counts), length(cell_types), cfg$label_col, nrow(pts)), "",
  "## Settings", "", md_table(settings), "",
  "## Patients per subtype and fold", "", md_table(sub_tab), "",
  "## Folds", "", md_table(fold_tab), "",
  sprintf(paste("*Types available* (Option B): at least one test patient AND at least %d training",
                "patient(s) each have >= %d cells of the type.",
                "*Types present*: the type appears in at least one simulated sample.",
                "*Excluded*: a test patient could donate the type, but fewer than %d training patient(s) can supply it."),
          cfg$ref_min_patients, cfg$min_donor_cells, cfg$ref_min_patients), "",
  "## Cell types not testable in any fold", "",
  sprintf("These types never appear in any fold's samples under Option B: %s. **%d of %d types are testable.**",
          if (length(never_testable)) paste0("`", never_testable, "`", collapse = ", ") else "none",
          length(cell_types) - length(never_testable), length(cell_types)), "",
  "## Cell types not present in every fold", "",
  sprintf(paste("*Patients that can supply*: patients with >= %d cells of the type (all folds).",
                "`+` present in samples; `s` available but not drawn (sampling chance, shrinks with more samples);",
                "`R` excluded by Option B (fewer than %d training patients can supply it);",
                "`X` no test patient in the fold has enough cells.",
                "*Reference gap*: folds where the type is in the samples but missing from the reference;",
                "always empty (checked before saving)."), cfg$min_donor_cells, cfg$ref_min_patients), "",
  md_table(miss), "",
  "## Output files", "",
  "- `patient_folds.csv`: patient, subtype, fold",
  "- `foldk_bulk.rds`: genes x samples summed raw counts, all genes",
  "- `foldk_truth_cellfrac.csv` / `foldk_truth_umifrac.csv`: samples x cell types true fractions (rows sum to 1)",
  "- `foldk_sample_log.csv`: template patient of each sample",
  "- `sessionInfo.txt`: R and package versions")
writeLines(report, here(cfg$out_dir, "simulation_report.md"))
cat(sprintf("\nNever testable (%d of %d types): %s\n", length(never_testable), length(cell_types),
            if (length(never_testable)) paste(never_testable, collapse = ", ") else "none"))
cat("\nDone. Outputs in", cfg$out_dir, "\n")