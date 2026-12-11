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
#   - The shared rule (deconv_utils.R) already keeps only types with >=
#     cfg$ref_min_patients reference patients. MuSiC needs cross-patient variation,
#     so music_min_patients is kept as a SAFEGUARD on top. In the comparison arm
#     (ref_min_patients = 2 = music_min_patients) it excludes nothing extra; if it
#     does, a warning is raised and logged. In the reproduction arm it may exclude
#     single-patient types (e.g. SIGLEC1); the log lists them.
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
#   - METABRIC mode: Steven's ref/metabric_linear.rds and resources/genes_common.txt exist.
#
# ANALYSIS ARMS (cfg$arm, config.R)
#   The reference includes only types with >= cfg$ref_min_patients patients (each
#   >= min_donor_cells cells): 2 in "comparison", 1 in "reproduction". Excluded types
#   are written as 0 and listed in the log.
#
# HOW TO RUN
#   Rscript scripts/run_music.R pseudobulk    # all folds, each with its own reference
#   Rscript scripts/run_music.R metabric      # METABRIC, reference from all 26 patients
#   Rscript scripts/run_music.R tumour_insample  # paper-style check: 26 whole-tumour pseudo-bulks,
#                                            #   reference from all 26 patients (in-sample)
#   Rscript scripts/run_music.R tumour_heldout   # the same 26, each with its fold's held-out reference
#   (tumour_* modes need scripts/simulate_tumour_pseudobulk.R; score with scripts/score_insample.R)
#   (No argument = pseudobulk.)  Other arm: ARM=reproduction Rscript scripts/run_music.R ...
#
# OUTPUTS (in cfg$results_dir = results/<arm>/fractions/; dev: ref/results_dev/<arm>/)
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
dataset <- dataset_of(mode)   # output prefix: pseudobulk, metabric, tumour_insample, tumour_heldout

sc     <- load_sc(cfg)
common <- load_common_genes(cfg, required = (mode == "metabric"))
jobs   <- make_jobs(mode, cfg, unique(sc$meta$patient))

log_lines <- c(sprintf("MuSiC %s | mode: %s | %s | %s", as.character(packageVersion("MuSiC")),
                       mode, if (cfg$dev_mode) "DEV MODE" else "FULL RUN", format(Sys.time())),
               cfg$arm_line,
               sprintf("Settings: music_min_patients=%d, min_donor_cells=%d, ref_max_cells=%d",
                       cfg$music_min_patients, cfg$min_donor_cells, cfg$ref_max_cells))
frac_w <- list()
frac_a <- list()

for (job in jobs) {
  check_bulk(job$bulk, job$name)

  # 1. Reference cells and genes for this job (same cells as every other method)
  ref_idx <- select_reference_cells(sc$meta, job$ref_patients, cfg, job$seed)
  samp_log <- reference_sampling_log(sc$meta, job$ref_patients, ref_idx, cfg, job$seed, job$name)
  lab     <- sc$meta$label[ref_idx]
  pat     <- sc$meta$patient[ref_idx]
  genes   <- intersect(rownames(sc$counts), rownames(job$bulk))
  if (!is.null(common)) genes <- intersect(genes, common)

  # 2. Types in the reference (shared rule) and MuSiC's own safeguard on top
  ref_types  <- sort(unique(lab))
  rule_excl  <- setdiff(sc$cell_types, ref_types)
  n_pat      <- rowSums(table(lab, pat) >= cfg$min_donor_cells)
  use_types  <- sort(names(n_pat)[n_pat >= cfg$music_min_patients])
  music_excl <- setdiff(ref_types, use_types)
  if (length(music_excl) && cfg$arm == "comparison")
    warning(job$name, ": music_min_patients excluded types beyond the shared rule: ",
            paste(music_excl, collapse = "; "), call. = FALSE)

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
    sprintf("  types excluded by shared rule (< %d patients with >= %d cells; written as 0): %s",
            cfg$ref_min_patients, cfg$min_donor_cells,
            if (length(rule_excl)) paste(rule_excl, collapse = "; ") else "none"),
    sprintf("  types excluded additionally by music_min_patients = %d (written as 0): %s%s",
            cfg$music_min_patients,
            if (length(music_excl)) paste(music_excl, collapse = "; ") else "none",
            if (length(music_excl) && cfg$arm == "comparison") "  [WARNING: unexpected in comparison arm]" else ""),
    samp_log)
  cat(sprintf("%s done: %d samples\n", job$name, ncol(job$bulk)))
}

write_fractions(stack_fractions(frac_w, sc$cell_types), sc$cell_types,
                here(cfg$results_dir, sprintf("%s_music.csv", dataset)))
write_fractions(stack_fractions(frac_a, sc$cell_types), sc$cell_types,
                here(cfg$results_dir, sprintf("%s_music_allgene.csv", dataset)))
writeLines(log_lines, here(cfg$results_dir, sprintf("%s_music_log.txt", dataset)))
cat(paste(log_lines, collapse = "\n"), "\n\nDone. Outputs in", cfg$results_dir, "\n")