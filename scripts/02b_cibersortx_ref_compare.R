#!/usr/bin/env Rscript
# scripts/02b_cibersortx_ref_compare.R
# =============================================================================
# PURPOSE
#   Export CIBERSORTx inputs for the METHOD COMPARISON, using exactly the same
#   labels, reference cells and genes as every other method (config.R +
#   deconv_utils.R: load_sc, select_reference_cells, make_jobs).
#   For the Wu et al. reproduction (Aim 1) use scripts/02_cibersortx_ref.R.
#   Comparison arm only (cfg$arm == "comparison", the default): the reference keeps
#   types with >= cfg$ref_min_patients (= 2) patients (deconv_utils.R); excluded
#   types are filled with 0 by 03_cibersortx_collect.R. Stops in any other arm,
#   because ref/cibersortx/cmp_<job>/ is not split by arm.
#
# HOW TO RUN (repo root, on a compute node / sbatch)
#   Rscript scripts/02b_cibersortx_ref_compare.R metabric
#   Rscript scripts/02b_cibersortx_ref_compare.R pseudobulk
#   then, per job:  sbatch slurm/02_cibersortx.sbatch cmp_<job>   (job = metabric, fold1..)
#
# OUTPUTS  ref/cibersortx/cmp_<job>/data/
#   refsample.txt   GeneSymbol + one column per reference cell (raw counts),
#                   header = CIBERSORTx-safe label
#   mixture.txt     GeneSymbol + bulk samples (linear / summed counts)
#   labels.tsv      safe label -> original label, for ALL cell types
#                   (03_cibersortx_collect.R maps back and fills missing types with 0)
#
# GENES  Symbols in the scRNA counts are updated with utils_symbols.R (counts of
#   merged symbols summed) so they match resources/genes_common.txt, then restricted to
#   genes in the bulk matrix and genes_common.
# =============================================================================
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(here) })
source(here("scripts", "config.R"))
source(here("scripts", "deconv_utils.R"))
source(here("scripts", "utils_symbols.R"))

mode <- match.arg(commandArgs(trailingOnly = TRUE)[1], c("metabric", "pseudobulk"))
need <- c("ref_max_cells", "metabric_file", "results_dir")
if (length(miss <- setdiff(need, names(cfg))))
  stop("config.R is missing ", paste(miss, collapse = ", "),
       " - scripts/config.R is out of date (missing fields above)")
if (cfg$arm != "comparison")
  stop("02b exports the comparison arm only (cfg$arm = '", cfg$arm,
       "'); use scripts/02_cibersortx_ref.R for the reproduction", call. = FALSE)
if (cfg$dev_mode) warning("dev_mode = TRUE: ref_max_cells = ", cfg$ref_max_cells,
                          " (test run only)", call. = FALSE)

sc <- load_sc(cfg)
# update symbols, sum rows that collapse to the same symbol
f <- factor(update_symbols(rownames(sc$counts)))
counts <- Matrix::fac2sparse(f) %*% sc$counts
common <- load_common_genes(cfg, required = (mode == "metabric"))

safe <- function(x) gsub("[^A-Za-z0-9_]", "_", x)
labs <- data.table(safe = safe(sc$cell_types), label = sc$cell_types)
stopifnot(!anyDuplicated(labs$safe))

write_tab <- function(M, header, path) {
  out <- data.table(GeneSymbol = rownames(M), as.matrix(M))
  setnames(out, c("GeneSymbol", header))
  fwrite(out, path, sep = "\t", quote = FALSE)
}

for (job in make_jobs(mode, cfg, unique(sc$meta$patient))) {
  ref_idx <- select_reference_cells(sc$meta, job$ref_patients, cfg, job$seed)
  check_bulk(job$bulk, job$name)
  # pseudo-bulk keeps the original scRNA symbols; METABRIC is already updated
  # (update is a no-op for approved symbols). Sum rows that collapse.
  job$bulk <- rowsum(job$bulk, update_symbols(rownames(job$bulk)))
  genes <- intersect(rownames(counts), rownames(job$bulk))
  if (!is.null(common)) genes <- intersect(genes, common)

  dir <- here("ref", "cibersortx", paste0("cmp_", job$name), "data")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  R <- counts[genes, ref_idx]
  write_tab(R, safe(sc$meta$label[ref_idx]), file.path(dir, "refsample.txt"))
  write_tab(job$bulk[genes, , drop = FALSE], colnames(job$bulk), file.path(dir, "mixture.txt"))
  fwrite(labs, file.path(dir, "labels.tsv"), sep = "\t")
  cat(sprintf("[%s] %d reference cells from %d patients, %d types, %d genes, %d bulk samples\n",
              job$name, length(ref_idx), length(job$ref_patients),
              length(unique(sc$meta$label[ref_idx])), length(genes), ncol(job$bulk)))
}
