# scripts/run_bayesprism.R
# =============================================================================
# PURPOSE
#   Estimate cell-type fractions with BayesPrism (Chu et al. 2022), using the
#   SAME labels, reference cells and genes as every other method
#   (config.R + deconv_utils.R: load_sc, select_reference_cells, make_jobs).
#
# WHAT IT ESTIMATES: FRACTION OF UMIs (reads), not of cells
#   BayesPrism models the bulk as a mix of reads from each cell type, so its
#   fractions are read/UMI fractions. Score it against foldk_truth_umifrac.csv.
#   Reported: the final (updated-reference) theta; the initial theta is saved too.
#
# MODEL SETTINGS (config.R, bp_*; BayesPrism vignette defaults, fixed in advance)
#   - reference = raw counts of the selected reference cells (cells x genes)
#   - cell type = cell state = label; key = cfg$bp_key (NULL: no malignant key)
#   - genes: scRNA symbols updated with utils_symbols.R (merged symbols summed),
#     restricted to genes in the bulk and resources/genes_common.txt, then
#     cleanup.genes(cfg$bp_gene_groups, exp.cells = cfg$bp_exp_cells) and, if
#     cfg$bp_protein_coding, select.gene.type("protein_coding")
#   - Gibbs seed = job seed (cfg$seed + k), so reruns are identical
#
# BEFORE RUNNING
#   - R 4.5.3 container + BayesPrism (slurm/00_r_container.sbatch).
#   - Pseudo-bulk mode: scripts/simulate_pseudobulk.R has been run.
#   - METABRIC mode: ref/metabric_linear.rds and resources/genes_common.txt exist.
#
# ANALYSIS ARMS (cfg$arm, config.R; ARM environment variable)
#   The reference includes only types with >= cfg$ref_min_patients patients (each
#   >= min_donor_cells cells; deconv_utils.R): 2 in "comparison" (default), 1 in
#   "reproduction". Excluded types are written as 0 and listed in the log.
#   Fractions go to cfg$results_dir = results/<arm>/fractions/ (dev: ref/results_dev/<arm>/).
#
# HOW TO RUN (repo root; heavy -> sbatch)
#   sbatch slurm/04_bayesprism.sbatch pseudobulk          # dev mode (default)
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch metabric
#   Cores: $SLURM_CPUS_PER_TASK (default 1).
#
# OUTPUTS (in cfg$results_dir)
#   <dataset>_bayesprism.csv          samples x cell types, final theta (agreed format)
#   <dataset>_bayesprism_initial.csv  initial theta (before reference update)
#   <dataset>_bayesprism_log.txt      reference size, genes kept at each filter, missing types
#   ref/bayesprism[_<arm>][_dev]/<job>.rds  full BayesPrism result object, per job (no suffix = comparison)
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(here)
  library(BayesPrism)
})
source(here("scripts", "config.R"))
source(here("scripts", "deconv_utils.R"))
source(here("scripts", "utils_symbols.R"))

args    <- commandArgs(trailingOnly = TRUE)
mode    <- if (length(args) >= 1) args[1] else "pseudobulk"
dataset <- dataset_of(mode)   # output prefix: pseudobulk, metabric, tumour_insample, tumour_heldout
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
# comparison arm keeps ref/bayesprism[_dev]; other arms get their own folder, so a
# reproduction run never overwrites the comparison objects
obj_dir <- here(paste0("ref/bayesprism", if (cfg$arm != "comparison") paste0("_", cfg$arm) else "",
                       if (cfg$dev_mode) "_dev" else ""))
dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)

sc     <- load_sc(cfg)
# Update scRNA symbols to current HGNC so they match genes_common/METABRIC;
# rows that collapse to one symbol are summed.
counts <- Matrix::fac2sparse(factor(update_symbols(rownames(sc$counts)))) %*% sc$counts
common <- load_common_genes(cfg, required = (mode == "metabric"))
jobs   <- make_jobs(mode, cfg, unique(sc$meta$patient))

# BayesPrism-safe labels (mapped back before writing)
safe <- function(x) gsub("[^A-Za-z0-9_]", "_", x)
labs <- setNames(sc$cell_types, safe(sc$cell_types))
stopifnot(!anyDuplicated(names(labs)))

log_lines <- c(sprintf("BayesPrism %s | mode: %s | %s | %s | %d cores",
                       packageVersion("BayesPrism"), mode,
                       if (cfg$dev_mode) "DEV MODE" else "FULL RUN", format(Sys.time()), n_cores),
               cfg$arm_line,
               sprintf("Settings: ref_max_cells=%d, gene groups removed=%s, exp.cells=%d, protein_coding=%s, key=%s",
                       cfg$ref_max_cells, paste(cfg$bp_gene_groups, collapse = "/"), cfg$bp_exp_cells,
                       cfg$bp_protein_coding, if (is.null(cfg$bp_key)) "none" else cfg$bp_key))
final_all <- initial_all <- list()

for (job in jobs) {
  t0 <- Sys.time()
  check_bulk(job$bulk, job$name)
  # pseudo-bulk keeps the original scRNA symbols; METABRIC is already updated
  # (no-op for approved symbols). Sum rows that collapse.
  bulk <- rowsum(job$bulk, update_symbols(rownames(job$bulk)))

  # 1. Reference cells and genes for this job
  ref_idx <- select_reference_cells(sc$meta, job$ref_patients, cfg, job$seed)
  lab     <- safe(sc$meta$label[ref_idx])
  genes   <- intersect(rownames(counts), rownames(bulk))
  if (!is.null(common)) genes <- intersect(genes, common)
  ref <- t(as.matrix(counts[genes, ref_idx]))           # cells x genes
  n_start <- ncol(ref)

  # 2. BayesPrism gene filters (on the reference only)
  ref <- cleanup.genes(input = ref, input.type = "count.matrix", species = "hs",
                       gene.group = cfg$bp_gene_groups, exp.cells = cfg$bp_exp_cells)
  n_clean <- ncol(ref)
  if (cfg$bp_protein_coding)
    ref <- select.gene.type(ref, gene.type = "protein_coding")
  genes <- colnames(ref)

  # 3. Fit
  prism <- new.prism(reference = ref, input.type = "count.matrix",
                     cell.type.labels = lab, cell.state.labels = lab, key = cfg$bp_key,
                     mixture = t(bulk[genes, , drop = FALSE]),
                     outlier.cut = cfg$bp_outlier_cut, outlier.fraction = cfg$bp_outlier_frac)
  rm(ref); invisible(gc())
  bp <- run.prism(prism = prism, n.cores = n_cores, gibbs.control = list(seed = job$seed))
  saveRDS(bp, file.path(obj_dir, paste0(job$name, ".rds")))

  back <- function(th) { colnames(th) <- labs[colnames(th)]; stopifnot(!anyNA(colnames(th))); th }
  final   <- back(get.fraction(bp, which.theta = "final", state.or.type = "type"))
  initial <- back(get.fraction(bp, which.theta = "first", state.or.type = "type"))
  final_all[[job$name]]   <- final / rowSums(final)
  initial_all[[job$name]] <- initial / rowSums(initial)

  missing <- setdiff(sc$cell_types, colnames(final))
  log_lines <- c(log_lines, "",
    sprintf("[%s] reference: %d cells from %d patients, %d types | bulk samples: %d",
            job$name, length(ref_idx), length(job$ref_patients), length(unique(lab)), ncol(bulk)),
    sprintf("  genes: %d shared with bulk/genes_common -> %d after cleanup.genes -> %d used%s",
            n_start, n_clean, length(genes), if (cfg$bp_protein_coding) " (protein-coding)" else ""),
    sprintf("  types excluded from reference (< %d patients with >= %d cells; written as 0): %s",
            cfg$ref_min_patients, cfg$min_donor_cells,
            if (length(missing)) paste(missing, collapse = "; ") else "none"),
    sprintf("  run time: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat(sprintf("%s done: %d samples, %.1f min\n", job$name, ncol(bulk),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# folds can miss different types (no reference cells): pad to all types (0) before stacking
pad <- function(th) { o <- matrix(0, nrow(th), length(sc$cell_types),
                                  dimnames = list(rownames(th), sc$cell_types))
                      o[, colnames(th)] <- th; o }
out <- function(suffix) here(cfg$results_dir, sprintf("%s_bayesprism%s.csv", dataset, suffix))
write_fractions(do.call(rbind, lapply(final_all, pad)),   sc$cell_types, out(""))
write_fractions(do.call(rbind, lapply(initial_all, pad)), sc$cell_types, out("_initial"))
writeLines(log_lines, here(cfg$results_dir, sprintf("%s_bayesprism_log.txt", dataset)))
cat(paste(log_lines, collapse = "\n"), "\n\nDone. Outputs in", cfg$results_dir, "\n")
