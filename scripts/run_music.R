# scripts/run_music.R
# =============================================================================
# PURPOSE
#   Estimate cell-type fractions with MuSiC (Wang et al. 2019, Nat Commun).
#   MuSiC is weighted non-negative least squares: it up-weights genes whose
#   expression is consistent ACROSS patients in the reference and down-weights
#   genes that vary a lot between patients. It also adjusts for cell size, so
#   its estimates are FRACTIONS OF CELLS: score against foldk_truth_cellfrac.csv.
#
# NOTES
#   - MuSiC needs the patient ID of every reference cell (it estimates
#     cross-patient variation), so a cell type must be present in at least
#     cfg$music_min_patients reference patients (each with >= min_donor_cells
#     cells). Types below that are excluded and written as 0; the log lists them.
#   - MuSiC also returns a plain NNLS estimate using all genes
#     (Est.prop.allgene). It is saved separately as a cross-check for run_nnls.R.
#     The two will not match exactly: run_nnls.R uses marker genes only.
#   - Written for MuSiC >= 1.0 (SingleCellExperiment input). Check the installed
#     version's arguments with: args(MuSiC::music_prop)
#   - Memory: MuSiC may convert the reference to a dense matrix. ref_max_cells in
#     config.R controls the reference size; lower it if R runs out of memory.
#
# BEFORE RUNNING
#   - conda activate decon ; run from the repo root; on an interactive node.
#   - Pseudo-bulk mode: scripts/simulate_pseudobulk.R has been run.
#   - METABRIC mode: Steven's ref/metabric_linear.rds and ref/common_genes.txt exist.
#
# HOW TO RUN
#   Rscript scripts/run_music.R pseudobulk    # all folds, each with its own reference
#   Rscript scripts/run_music.R metabric      # METABRIC, reference from all 26 patients
#   (No argument = pseudobulk.)
#
# OUTPUTS (in cfg$results_dir)
#   <dataset>_music.csv           MuSiC weighted estimates (agreed format)
#   <dataset>_music_allgene.csv   MuSiC's plain all-gene NNLS estimates (cross-check)
#   <dataset>_music_log.txt       reference size, genes used, excluded types
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(here)
  library(SingleCellExperiment)
  library(MuSiC)
})
source(here("scripts", "config.R"))
source(here("scripts", "deconv_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "pseudobulk"
dataset <- if (mode == "metabric") "metabric" else "pseudobulk"

sc     <- load_sc(cfg)
common <- load_common_genes(cfg, required = (mode == "metabric"))
jobs   <- make_jobs(mode, cfg, unique(sc$meta$patient))

log_lines <- c(sprintf("MuSiC %s | mode: %s | %s | %s", as.character(packageVersion("MuSiC")),
                       mode, if (cfg$dev_mode) "DEV MODE" else "FULL RUN", format(Sys.time())),
               sprintf("Settings: music_min_patients=%d, min_donor_cells=%d, ref_max_cells=%d",
                       cfg$music_min_patients, cfg$min_donor_cells, cfg$ref_max_cells))
frac_w <- list()
frac_a <- list()

for (job in jobs) {
  check_bulk(job$bulk, job$name)

  # 1. Reference cells and genes for this job (same cells as every other method)
  ref_idx <- select_reference_cells(sc$meta, job$ref_patients, cfg, job$seed)
  lab     <- sc$meta$label[ref_idx]
  pat     <- sc$meta$patient[ref_idx]
  genes   <- intersect(rownames(sc$counts), rownames(job$bulk))
  if (!is.null(common)) genes <- intersect(genes, common)

  # 2. Cell types with enough reference patients for MuSiC
  n_pat     <- rowSums(table(lab, pat) >= cfg$min_donor_cells)
  use_types <- sort(names(n_pat)[n_pat >= cfg$music_min_patients])
  excluded  <- setdiff(sc$cell_types, use_types)

  # 3. Build the reference object MuSiC expects
  sce <- SingleCellExperiment(
    assays  = list(counts = sc$counts[genes, ref_idx]),
    colData = S4Vectors::DataFrame(cellType = lab, sampleID = pat))

  # 4. Run MuSiC
  est <- music_prop(bulk.mtx = job$bulk[genes, , drop = FALSE], sc.sce = sce,
                    clusters = "cellType", samples = "sampleID",
                    select.ct = use_types, verbose = FALSE)
  frac_w[[job$name]] <- est$Est.prop.weighted
  frac_a[[job$name]] <- est$Est.prop.allgene

  log_lines <- c(log_lines, "",
    sprintf("[%s] reference: %d cells from %d patients | genes shared with bulk: %d | types used: %d",
            job$name, length(ref_idx), length(job$ref_patients), length(genes), length(use_types)),
    sprintf("  types excluded (fewer than %d reference patients; written as 0): %s",
            cfg$music_min_patients,
            if (length(excluded)) paste(excluded, collapse = "; ") else "none"))
  cat(sprintf("%s done: %d samples\n", job$name, ncol(job$bulk)))
}

write_fractions(do.call(rbind, frac_w), sc$cell_types,
                here(cfg$results_dir, sprintf("%s_music.csv", dataset)))
write_fractions(do.call(rbind, frac_a), sc$cell_types,
                here(cfg$results_dir, sprintf("%s_music_allgene.csv", dataset)))
writeLines(log_lines, here(cfg$results_dir, sprintf("%s_music_log.txt", dataset)))
cat(paste(log_lines, collapse = "\n"), "\n\nDone. Outputs in", cfg$results_dir, "\n")