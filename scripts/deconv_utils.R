# scripts/deconv_utils.R
# =============================================================================
# PURPOSE
#   Shared helper functions used by every deconvolution script (run_nnls.R,
#   run_music.R, and later the exports for CIBERSORTx and BayesPrism). Keeping
#   them in one file guarantees every method gets the SAME labels, the SAME
#   reference cells, the SAME genes, and writes the SAME output format.
#
# HOW TO USE IT
#   You don't run this file directly. Scripts load it with:
#       source(here("scripts", "deconv_utils.R"))
#   after loading scripts/config.R.
#
# WHAT'S IN HERE
#   load_sc()                 load single-cell data, apply label decisions from config.R
#   reference_types()         cell types allowed in a reference (shared ref_min_patients rule)
#   select_reference_cells()  pick reference cells for a set of patients (allowed types only,
#                             capped per patient or paper-style 15% per type, fixed seed)
#   reference_sampling_log()  per-type table of the 15% sampling, for the job logs
#   load_common_genes()       read the shared scRNA-METABRIC gene list
#   make_jobs()               list what to deconvolve: each pseudo-bulk fold, METABRIC, or the
#                             whole-tumour pseudo-bulks (in-sample / held-out check)
#   dataset_of()              output file prefix for a mode (pseudobulk, metabric, tumour_*)
#   check_bulk()              sanity checks on a bulk matrix before deconvolving it
#   stack_fractions()         pad each job's fractions to all cell types (0), then stack
#   write_fractions()         save fractions in the agreed format and check rows sum to 1
#
# ANALYSIS ARMS (cfg$arm, set in config.R)
#   Every reference built here (NNLS, MuSiC, BayesPrism, CIBERSORTx comparison export)
#   includes a cell type only if >= cfg$ref_min_patients reference patients each have
#   >= cfg$min_donor_cells cells of it: 2 in the "comparison" arm (identical types for
#   all methods), 1 in the "reproduction" arm. Excluded types are written as 0.
#
# AGREED OUTPUT FORMAT (all methods, both teammates)
#   One CSV per method and dataset: rows = samples, columns = ALL cell types
#   (names exactly as in the labels), values = fractions summing to 1 per row.
#   A cell type the method could not estimate (e.g. missing from that fold's
#   reference) is written as 0.
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(here)
})
source(here("scripts", "utils_symbols.R"))   # update_symbols(), update_row_symbols()

# ---- Load single-cell data and apply label decisions (merge / drop) ---------
# Returns list(counts = genes x cells, meta = per-cell table with added columns
# `label`, `patient`, `subtype`, cell_types = sorted unique labels).
# Gene symbols are updated to current HGNC (utils_symbols.R; counts of symbols that
# merge are summed) so they match resources/genes_common.txt and METABRIC.
# NOTE: simulate_pseudobulk.R applies the same label rules with its own copy of this
# code, and keeps the ORIGINAL symbols; make_jobs() updates the pseudo-bulk to match.
load_sc <- function(cfg) {
  sc     <- readRDS(here(cfg$sc_rds))
  counts <- sc$counts
  meta   <- sc$meta
  stopifnot(identical(colnames(counts), rownames(meta)))
  counts <- update_row_symbols(counts)

  label <- as.character(meta[[cfg$label_col]])
  to_merge <- label %in% names(cfg$merge_map)
  label[to_merge] <- unname(cfg$merge_map[label[to_merge]])
  keep <- !(label %in% cfg$drop_types)

  counts       <- counts[, keep]
  meta         <- meta[keep, , drop = FALSE]
  meta$label   <- label[keep]
  meta$patient <- as.character(meta[[cfg$patient_col]])
  meta$subtype <- as.character(meta[[cfg$subtype_col]])

  list(counts = counts, meta = meta, cell_types = sort(unique(meta$label)))
}

# ---- Cell types allowed in a reference (shared rule) -------------------------
# A type is included only if at least cfg$ref_min_patients of `patients` each have
# >= cfg$min_donor_cells cells of it. simulate_pseudobulk.R applies the same rule to
# each fold's training patients (Option B), so a fold never contains a type its
# reference lacks.
reference_types <- function(meta, patients, cfg) {
  in_ref <- meta$patient %in% patients
  n      <- table(meta$label[in_ref], meta$patient[in_ref])   # types x patients
  sort(rownames(n)[rowSums(n >= cfg$min_donor_cells) >= cfg$ref_min_patients])
}

# ---- Pick the reference cells for a given set of patients -------------------
# Only types passing reference_types(), then sampled at random with a fixed seed
# according to cfg$ref_sampling:
#   "cap"      at most cfg$ref_max_cells cells per patient per type.
#   "fraction" Wu et al.'s group_by(celltype) %>% sample_frac(ref_fraction): for each type
#              (C-locale order, as dplyr >= 1.1 sorts groups), sample.int(n, round(n * fraction))
#              of the type's cells pooled across `patients`.
# Same patients + same seed -> same cells, whichever method calls it.
# Returns column indices into the counts matrix.
select_reference_cells <- function(meta, patients, cfg, seed) {
  set.seed(seed)
  idx    <- which(meta$patient %in% patients &
                  meta$label %in% reference_types(meta, patients, cfg))
  if (cfg$ref_sampling == "fraction") {
    by_type <- split(idx, meta$label[idx])
    by_type <- by_type[sort(names(by_type), method = "radix")]
    picked  <- lapply(by_type, function(g) g[sample.int(length(g), round(length(g) * cfg$ref_fraction))])
    return(sort(unlist(picked, use.names = FALSE)))
  }
  if (cfg$ref_sampling != "cap") stop('cfg$ref_sampling must be "cap" or "fraction"')
  groups <- split(idx, paste(meta$patient[idx], meta$label[idx], sep = "||"))
  picked <- lapply(groups, function(g) {
    if (length(g) <= cfg$ref_max_cells) g else g[sample.int(length(g), cfg$ref_max_cells)]
  })
  sort(unlist(picked, use.names = FALSE))
}

# ---- Log how the "fraction" reference was sampled ----------------------------
# Returns log lines (character(0) under "cap", so comparison-arm logs are unchanged):
# per type, cells and patients before and after sampling, and how many patients still
# have >= min_donor_cells sampled cells (what run_music.R's music_min_patients checks).
# Warns, without stopping, for types with < 10 sampled cells or below MuSiC's minimum.
reference_sampling_log <- function(meta, patients, ref_idx, cfg, seed, job_name) {
  if (cfg$ref_sampling != "fraction") return(character(0))
  types  <- reference_types(meta, patients, cfg)
  before <- meta[meta$patient %in% patients & meta$label %in% types, c("label", "patient")]
  after  <- meta[ref_idx, c("label", "patient")]
  n_after_pt <- table(factor(after$label, levels = types), after$patient)
  tab <- data.frame(
    cell_type          = types,
    cells_before       = as.vector(table(factor(before$label, levels = types))),
    cells_after        = as.vector(table(factor(after$label,  levels = types))),
    patients_before    = as.vector(rowSums(table(factor(before$label, levels = types), before$patient) > 0)),
    patients_after     = as.vector(rowSums(n_after_pt > 0)),
    patients_min_cells = as.vector(rowSums(n_after_pt >= cfg$min_donor_cells)))
  few   <- tab$cell_type[tab$cells_after < 10]
  music <- tab$cell_type[tab$patients_min_cells < cfg$music_min_patients]
  tab$note <- ifelse(tab$cell_type %in% few & tab$cell_type %in% music, "<10 cells; below MuSiC minimum",
              ifelse(tab$cell_type %in% few, "<10 cells", ifelse(tab$cell_type %in% music, "below MuSiC minimum", "")))
  old <- options(width = 200); on.exit(options(old))   # keep the table on one line per type
  if (length(few))
    warning(job_name, ": < 10 sampled reference cells: ", paste(few, collapse = "; "), call. = FALSE)
  if (length(music))
    warning(job_name, ": < ", cfg$music_min_patients, " patients with >= ", cfg$min_donor_cells,
            " sampled cells (MuSiC will drop): ", paste(music, collapse = "; "), call. = FALSE)
  c(sprintf("  reference sampling: %g of each type's cells pooled across %d patients, seed %d -> %d of %d cells",
            cfg$ref_fraction, length(patients), seed, sum(tab$cells_after), sum(tab$cells_before)),
    sprintf("  (patients_min_cells = patients with >= %d sampled cells; MuSiC needs >= %d)",
            cfg$min_donor_cells, cfg$music_min_patients),
    paste0("    ", capture.output(print(tab, row.names = FALSE, right = FALSE))))
}

# ---- Shared gene list --------------------------------------------------------
# For METABRIC the list is required. For pseudo-bulk dev testing it may not
# exist yet; then all genes are used, with a warning.
load_common_genes <- function(cfg, required = FALSE) {
  f <- here(cfg$common_genes_file)
  if (file.exists(f)) return(unique(trimws(readLines(f))))
  if (required) stop("Shared gene list not found: ", cfg$common_genes_file)
  warning("No shared gene list (", cfg$common_genes_file,
          ") - using all genes. Fine for dev testing only.", call. = FALSE)
  NULL
}

# ---- What to deconvolve -----------------------------------------------------
# mode = "pseudobulk": one job per fold. The reference uses ONLY the other folds'
#                      patients (never the fold's own test patients).
# mode = "metabric"  : one job, reference from all patients.
# Paper-style in-sample check (whole-tumour pseudo-bulks, one per patient, from
# scripts/simulate_tumour_pseudobulk.R):
# mode = "tumour_insample": one job, all 26 tumours, reference from all patients
#                      (the METABRIC reference, so the test cells are in it: Wu's check).
# mode = "tumour_heldout" : one job per fold, that fold's tumours, reference from the
#                      other folds (the same references as "pseudobulk").
# Each job: list(name, bulk = genes x samples matrix, ref_patients, seed)
# Reference seed: cfg$seed (+ k for fold k) under "cap"; cfg$ref_seed (+ k) under
# "fraction", so METABRIC uses exactly the paper's seed.
# Pseudo-bulk is built from the original scRNA symbols, so its rows are updated
# here exactly as load_sc() updates the reference (METABRIC is already updated).
tumour_modes <- c("tumour_insample", "tumour_heldout")

# Output file prefix for a mode: <dataset>_<method>.csv
dataset_of <- function(mode) if (mode %in% c("metabric", tumour_modes)) mode else "pseudobulk"

make_jobs <- function(mode, cfg, all_patients) {
  seed0 <- if (cfg$ref_sampling == "fraction") cfg$ref_seed else cfg$seed
  if (mode %in% tumour_modes) {
    f <- here(cfg$out_dir, "tumours_bulk.rds")
    if (!file.exists(f)) stop("Run scripts/simulate_tumour_pseudobulk.R first (", f, " not found)")
    bulk  <- update_row_symbols(as.matrix(readRDS(f)))
    folds <- read.csv(here(cfg$out_dir, "patient_folds.csv"), stringsAsFactors = FALSE)
    if (!setequal(colnames(bulk), folds$patient)) stop("tumours_bulk.rds and patient_folds.csv list different patients")
    if (mode == "tumour_insample")
      return(list(list(name = "tumours_insample", bulk = bulk, ref_patients = all_patients, seed = seed0)))
    # Job names differ from "pseudobulk" mode's fold jobs, so cached per-job objects never collide
    return(lapply(sort(unique(folds$fold)), function(k) list(
      name         = paste0("tumours_fold", k),
      bulk         = bulk[, folds$patient[folds$fold == k], drop = FALSE],
      ref_patients = folds$patient[folds$fold != k],
      seed         = seed0 + k)))
  }
  if (mode == "pseudobulk") {
    f <- here(cfg$out_dir, "patient_folds.csv")
    if (!file.exists(f)) stop("Run scripts/simulate_pseudobulk.R first (", f, " not found)")
    folds <- read.csv(f, stringsAsFactors = FALSE)
    lapply(sort(unique(folds$fold)), function(k) list(
      name         = paste0("fold", k),
      bulk         = update_row_symbols(as.matrix(readRDS(here(cfg$out_dir, sprintf("fold%d_bulk.rds", k))))),
      ref_patients = folds$patient[folds$fold != k],
      seed         = seed0 + k))
  } else if (mode == "metabric") {
    f <- here(cfg$metabric_file)
    if (!file.exists(f)) stop("METABRIC matrix not found: ", cfg$metabric_file)
    list(list(name = "metabric", bulk = as.matrix(readRDS(f)),
              ref_patients = all_patients, seed = seed0))
  } else {
    stop("mode must be 'pseudobulk', 'metabric', 'tumour_insample' or 'tumour_heldout', not '", mode, "'")
  }
}

# ---- Sanity checks on a bulk matrix ------------------------------------------
check_bulk <- function(bulk, name) {
  if (is.null(rownames(bulk)) || is.null(colnames(bulk)))
    stop(name, ": bulk matrix needs gene names (rows) and sample IDs (columns)")
  if (anyDuplicated(rownames(bulk))) stop(name, ": duplicated gene names in bulk matrix")
  if (anyNA(bulk))                    stop(name, ": bulk matrix contains NA values")
  if (any(bulk < 0))                  stop(name, ": negative values - is it still log-scale?")
  if (max(bulk) < 30)
    warning(name, ": maximum value is ", round(max(bulk), 1),
            " - this looks like log scale. Deconvolution needs LINEAR values.", call. = FALSE)
  invisible(TRUE)
}

# ---- Stack per-job fractions -------------------------------------------------
# Each job's columns are its own reference types, which differ between folds, so
# pad every job to all cell types (0) before stacking (rbind would fail or misalign).
stack_fractions <- function(frac_list, cell_types) {
  do.call(rbind, lapply(frac_list, function(f) {
    out <- matrix(0, nrow(f), length(cell_types), dimnames = list(rownames(f), cell_types))
    out[, colnames(f)] <- f
    out
  }))
}

# ---- Save fractions in the agreed format -------------------------------------
# frac: samples x (cell types the method estimated). Missing types are filled with 0.
write_fractions <- function(frac, cell_types, path) {
  stopifnot(all(colnames(frac) %in% cell_types))
  out <- matrix(0, nrow(frac), length(cell_types),
                dimnames = list(rownames(frac), cell_types))
  out[, colnames(frac)] <- frac
  s  <- rowSums(out)
  ok <- is.na(s) | abs(s - 1) < 1e-6
  if (!all(ok)) stop("Rows do not sum to 1: ", paste(rownames(out)[!ok], collapse = ", "))
  if (any(is.na(s))) warning(sum(is.na(s)), " sample(s) could not be estimated (NA rows)", call. = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(out, path)
  invisible(out)
}