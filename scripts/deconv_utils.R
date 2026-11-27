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
#   select_reference_cells()  pick reference cells for a set of patients (capped, fixed seed)
#   load_common_genes()       read the shared scRNA-METABRIC gene list
#   make_jobs()               list what to deconvolve: each pseudo-bulk fold, or METABRIC
#   check_bulk()              sanity checks on a bulk matrix before deconvolving it
#   write_fractions()         save fractions in the agreed format and check rows sum to 1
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

# ---- Load single-cell data and apply label decisions (merge / drop) ---------
# Returns list(counts = genes x cells, meta = per-cell table with added columns
# `label`, `patient`, `subtype`, cell_types = sorted unique labels).
# NOTE: simulate_pseudobulk.R applies the same rules with its own copy of this code.
load_sc <- function(cfg) {
  sc     <- readRDS(here(cfg$sc_rds))
  counts <- sc$counts
  meta   <- sc$meta
  stopifnot(identical(colnames(counts), rownames(meta)))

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

# ---- Pick the reference cells for a given set of patients -------------------
# At most cfg$ref_max_cells cells per patient per type, chosen at random with a
# fixed seed. Same patients + same seed -> same cells, whichever method calls it.
# Returns column indices into the counts matrix.
select_reference_cells <- function(meta, patients, cfg, seed) {
  set.seed(seed)
  idx    <- which(meta$patient %in% patients)
  groups <- split(idx, paste(meta$patient[idx], meta$label[idx], sep = "||"))
  picked <- lapply(groups, function(g) {
    if (length(g) <= cfg$ref_max_cells) g else g[sample.int(length(g), cfg$ref_max_cells)]
  })
  sort(unlist(picked, use.names = FALSE))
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
# Each job: list(name, bulk = genes x samples matrix, ref_patients, seed)
make_jobs <- function(mode, cfg, all_patients) {
  if (mode == "pseudobulk") {
    f <- here(cfg$out_dir, "patient_folds.csv")
    if (!file.exists(f)) stop("Run scripts/simulate_pseudobulk.R first (", f, " not found)")
    folds <- read.csv(f, stringsAsFactors = FALSE)
    lapply(sort(unique(folds$fold)), function(k) list(
      name         = paste0("fold", k),
      bulk         = as.matrix(readRDS(here(cfg$out_dir, sprintf("fold%d_bulk.rds", k)))),
      ref_patients = folds$patient[folds$fold != k],
      seed         = cfg$seed + k))
  } else if (mode == "metabric") {
    f <- here(cfg$metabric_file)
    if (!file.exists(f)) stop("METABRIC matrix not found: ", cfg$metabric_file)
    list(list(name = "metabric", bulk = as.matrix(readRDS(f)),
              ref_patients = all_patients, seed = cfg$seed))
  } else {
    stop("mode must be 'pseudobulk' or 'metabric', not '", mode, "'")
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