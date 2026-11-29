# scripts/config.R
# =============================================================================
# SHARED SETTINGS for the deconvolution project scripts.
#
# WHAT THIS FILE IS
#   Every analysis script starts with   source(here("scripts", "config.R"))
#   and reads its settings from the `cfg` list below. Decisions (which cell-type
#   labels to merge, how many folds, random seed...) live HERE, in one place,
#   so all scripts and both teammates use identical values.
#
# HOW TO USE IT
#   - You never run this file on its own; the other scripts load it.
#   - To change a decision, edit the value here, save, and re-run the script
#     that uses it. Do not copy these values into other scripts.
#   - dev_mode = TRUE makes everything small and fast for testing code.
#     Set it to FALSE for the real (full-size) run.
#
# OPEN DECISIONS (agree as a team before the full run)
#   1. merge_map  : which labels to merge (e.g. the four cycling states -> "Cycling")
#   2. drop_types : labels to remove (e.g. a type seen in only one patient)
#   3. n_folds and rare-type handling for the pseudo-bulk
#   4. ref_max_cells : cells per patient per type in the reference (shared by ALL methods,
#      including Steven's CIBERSORTx and BayesPrism exports)
#   5. NNLS marker settings (nnls_*), fixed BEFORE looking at accuracy results
# =============================================================================

cfg <- list(
  # ---- Input file and metadata column names ----
  sc_rds      = "ref/wu_sc_raw.rds",   # made by scripts/build_scRNA_ref.R (list: $counts, $meta)
  label_col   = "celltype_subset",     # annotation tier used as cell types (major=9, minor=29, subset=49)
  patient_col = "orig.ident",          # 26 patients
  subtype_col = "subtype",             # ER+ / HER2+ / TNBC, used to balance the folds

  # ---- Cell-type decisions (still to agree) ----
  # Named vector: names = original label, value = new merged label.
  # Uncomment lines to merge. Left empty = no merging.
  merge_map = c(
    # "Cycling_Myeloid"   = "Cycling",
    # "Cancer Cycling"    = "Cycling",
    # "Cycling PVL"       = "Cycling",
    # "T_cells_c11_MKI67" = "Cycling"
  ),
  drop_types = character(0),           # e.g. c("Myeloid_c5_Macrophage_3_SIGLEC1")  (1 patient only)

  # ---- Pseudo-bulk simulation (scripts/simulate_pseudobulk.R) ----
  n_folds            = 5,     # patients split into this many groups (each group is a test set once)
  n_samples_per_fold = 100,   # simulated bulk samples made from each fold's test patients
  cells_per_sample   = 2000,  # number of single cells summed into one simulated bulk sample
  min_donor_cells    = 5,     # a patient needs >= this many cells of a type to supply that type
  dirichlet_alpha    = 100,   # how closely mixtures follow the template patient (higher = closer)
  seed               = 2026,  # fixed random seed -> identical results on every run

  # ---- Reference built for each deconvolution run (shared by ALL methods) ----
  # The reference is a random subset of cells: at most ref_max_cells per patient per type.
  # This keeps memory manageable, and because the selection uses a fixed seed, every
  # method (NNLS, MuSiC, CIBERSORTx, BayesPrism) gets exactly the same reference cells.
  ref_max_cells = 200,

  # ---- NNLS (scripts/run_nnls.R) ----
  nnls_n_markers   = 50,     # marker genes kept per cell type
  nnls_min_cpm     = 10,     # a marker must average >= this CPM in its own cell type
  nnls_scale_genes = FALSE,  # FALSE = plain NNLS baseline. TRUE = rescale each gene so
                             # highly expressed markers don't dominate the fit

  # ---- MuSiC (scripts/run_music.R) ----
  music_min_patients = 2,    # MuSiC uses variation ACROSS patients, so a type needs >= this many
                             # reference patients (each with >= min_donor_cells cells) to be included

  # ---- BayesPrism (scripts/run_bayesprism.R; Steven) ----
  # Fixed in advance, BayesPrism vignette defaults. Cell type = cell state = label
  # (so the final, updated theta is at the same resolution as the other methods).
  bp_gene_groups     = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"),  # removed (cleanup.genes)
  bp_exp_cells       = 5,      # gene must be detected in >= this many reference cells
  bp_protein_coding  = TRUE,   # keep protein-coding genes only (select.gene.type)
  bp_key             = NULL,   # malignant type for per-sample tumour profiles; NULL = none
  bp_outlier_cut     = 0.01,   # new.prism defaults: drop genes taking > outlier_cut of the reads
  bp_outlier_frac    = 0.1,    #   in > outlier_frac of bulk samples

  # ---- METABRIC input (processed by Steven: genes x samples, linear scale, no NAs) ----
  metabric_file = "ref/metabric_linear.rds",

  # ---- Shared gene list (scRNA-METABRIC overlap, one gene symbol per line) ----
  common_genes_file = "ref/genes_common.txt",

  # ---- Quick test mode ----
  dev_mode = as.logical(Sys.getenv("DEV_MODE", "TRUE")),  # TRUE: tiny test run. FALSE: full run.
                              # Default TRUE; a full run sets DEV_MODE=FALSE in its sbatch, so
                              # this file never needs editing to switch.

  out_dir     = "ref/pseudobulk",     # simulation outputs (git-ignored)
  results_dir = "results/fractions"   # estimated fractions from every method (small; committed)
)

# In dev mode, shrink everything and write to separate, git-ignored folders so test
# outputs never get mixed up with real ones.
if (cfg$dev_mode) {
  cfg$n_samples_per_fold <- 5
  cfg$cells_per_sample   <- 500
  cfg$ref_max_cells      <- 10   # small reference so MuSiC fits in memory while testing
  cfg$out_dir            <- "ref/pseudobulk_dev"
  cfg$results_dir        <- "ref/results_dev"
}