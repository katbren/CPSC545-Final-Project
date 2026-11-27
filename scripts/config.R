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
#   Both start EMPTY, so scripts currently use all 49 `celltype_subset` labels.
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

  # ---- Quick test mode ----
  dev_mode = TRUE,            # TRUE: tiny run to test code. FALSE: full run for real results.

  out_dir = "ref/pseudobulk", # where simulation outputs are written (inside the git-ignored ref/)

  # ---- Shared gene list (METABRIC overlap; used later at the deconvolution step) ----
  common_genes_file = "ref/genes_common.txt"
)

# In dev mode, shrink the run and write to a separate folder so test outputs
# never get mixed up with real ones.
if (cfg$dev_mode) {
  cfg$n_samples_per_fold <- 5
  cfg$cells_per_sample   <- 500
  cfg$out_dir            <- "ref/pseudobulk_dev"
}