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
#     Set it to FALSE for the real (full-size) run (DEV_MODE=FALSE in the sbatch).
#   - arm picks the analysis arm (ARM environment variable, default "comparison"):
#       "comparison"   method comparison. ref_min_patients = 2, so all methods share an
#                      identical set of cell types (45 on METABRIC: the SIGLEC1 macrophages
#                      come from one patient and are excluded).
#       "reproduction" CIBERSORTx reproduction of Wu et al. ref_min_patients = 1, all 46 types;
#                      reference cells sampled as in the paper (ref_sampling = "fraction", 15%).
#     Shared rule for EVERY reference (all methods, both datasets, deconv_utils.R): a cell type
#     is included only if >= ref_min_patients of the reference patients each have
#     >= min_donor_cells cells of it. Excluded types are written as 0 and logged.
#     Each arm writes to its own folders (end of this file).
#
# DECIDED
#   - merge_map: the four cycling states -> "Cycling" (49 -> 46 types, Wu ED Fig. 10a,b)
#   - drop_types: none (rare types are handled by ref_min_patients and Option B)
#   - n_folds = 5, seed = 2026, min_donor_cells = 5; two arms (see above)
# OPEN DECISIONS (agree as a team before the full run)
#   4. ref_max_cells : cells per patient per type in the comparison-arm reference (shared by
#      ALL methods, including Steven's CIBERSORTx and BayesPrism exports). The reproduction
#      arm uses the paper's 15% per type instead (ref_fraction, ref_seed).
#   5. NNLS marker settings (nnls_*), fixed BEFORE looking at accuracy results
# =============================================================================

cfg <- list(
  # ---- Input file and metadata column names ----
  sc_rds      = "ref/wu_sc_raw.rds",   # made by scripts/build_scRNA_ref.R (list: $counts, $meta)
  label_col   = "celltype_subset",     # annotation tier used as cell types (major=9, minor=29, subset=49)
  patient_col = "orig.ident",          # 26 patients
  subtype_col = "subtype",             # ER+ / HER2+ / TNBC, used to balance the folds

  # ---- Cell-type decisions (agreed: 46 types) ----
  # Named vector: names = original label, value = new merged label.
  merge_map = c(
    "Cycling_Myeloid"   = "Cycling",
    "Cancer Cycling"    = "Cycling",
    "Cycling PVL"       = "Cycling",
    "T_cells_c11_MKI67" = "Cycling"
  ),
  drop_types = character(0),           # agreed: drop nothing

  # ---- Analysis arm (see header): "comparison" (default) or "reproduction" ----
  arm = Sys.getenv("ARM", "comparison"),

  # ---- Pseudo-bulk simulation (scripts/simulate_pseudobulk.R) ----
  n_folds            = 5,     # patients split into this many groups (each group is a test set once)
  n_samples_per_fold = 100,   # simulated bulk samples made from each fold's test patients
  cells_per_sample   = 2000,  # number of single cells summed into one simulated bulk sample
  min_donor_cells    = 5,     # a patient needs >= this many cells of a type to supply that type
  dirichlet_alpha    = 100,   # how closely mixtures follow the template patient (higher = closer)
  seed               = 2026,  # fixed random seed -> identical results on every run

  # ---- Reference built for each deconvolution run (shared by ALL methods) ----
  # The reference is a random subset of cells, chosen by cfg$ref_sampling (set per arm below):
  #   "cap"      (comparison)   at most ref_max_cells cells per patient per type.
  #   "fraction" (reproduction) Wu et al.'s rule: a random ref_fraction of each type's cells,
  #              pooled across the reference patients (their code: set.seed(123);
  #              group_by(celltype) %>% sample_frac(0.15)). Seed ref_seed + k for fold k,
  #              ref_seed for METABRIC.
  # Because the selection uses a fixed seed, every method (NNLS, MuSiC, CIBERSORTx,
  # BayesPrism) gets exactly the same reference cells.
  ref_max_cells = 200,
  ref_fraction  = 0.15,   # paper
  ref_seed      = 123,    # paper

  # ---- NNLS (scripts/run_nnls.R) ----
  nnls_n_markers   = 50,     # marker genes kept per cell type
  nnls_min_cpm     = 10,     # a marker must average >= this CPM in its own cell type
  nnls_scale_genes = FALSE,  # FALSE = plain NNLS baseline. TRUE = rescale each gene so
                             # highly expressed markers don't dominate the fit

  # ---- MuSiC (scripts/run_music.R) ----
  music_min_patients = 2,    # safeguard: MuSiC uses variation ACROSS patients, so a type needs
                             # >= this many reference patients (each with >= min_donor_cells cells).
                             # In the comparison arm the shared rule already guarantees this.

  # ---- BayesPrism (scripts/run_bayesprism.R; Steven) ----
  # Fixed in advance, BayesPrism vignette defaults. Cell type = cell state = label
  # (so the final, updated theta is at the same resolution as the other methods).
  bp_gene_groups     = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"),  # removed (cleanup.genes)
  bp_exp_cells       = 5,      # gene must be detected in >= this many reference cells
  bp_protein_coding  = TRUE,   # keep protein-coding genes only (select.gene.type)
  bp_key             = NULL,   # malignant type for per-sample tumour profiles; NULL = none
  bp_outlier_cut     = 0.01,   # new.prism defaults: drop genes taking > outlier_cut of the reads
  bp_outlier_frac    = 0.1,    #   in > outlier_frac of bulk samples

  # ---- Scoring (scripts/score_pseudobulk.R) and agreement (scripts/metabric_agreement.R) ----
  # Methods looked for, as <dataset>_<method>.csv in results_dir; missing ones are skipped (logged).
  methods            = c("nnls", "music", "music_allgene", "cibersortx", "bayesprism"),
  # truth used for each method's PRIMARY score; anything not listed uses "cell"
  primary_truth      = c(bayesprism = "umi"),
  # Threshold 1 (paper-equivalent): the r needed for p < 0.05 (two-sided) at n = 26 tumours.
  # Computed in code (score_utils.R::r_critical), ~0.388.
  score_paper_n      = 26,
  # Threshold 2 (ours): effect-size bar for 500 non-independent mixtures
  score_r_strict     = 0.5,
  # a type is testable only if it is present (true fraction > 0) in at least this many mixtures
  score_min_present  = 20,
  # paper reference values, printed next to our results (Wu et al. 2021, Extended Data Fig. 10a)
  paper_n_reliable   = 32,
  paper_median_r     = 0.64,
  # METABRIC agreement: a method's correlations on a type count only if it gives that type a
  # non-zero fraction in >= this many tumours (else status "sparse_<method>"; r still reported).
  # Without it, near-all-zero columns give r = 1 or 0 from one or two tumours.
  agree_min_nonzero  = 20,

  # ---- Ecotypes (scripts/ecotypes.R): Wu et al.'s consensus clustering, fixed in advance ----
  # cola::consensus_partition on z-scored fractions (cell types x tumours), skmeans, all types.
  eco_k                = 9,     # ecotypes (Wu fixed k = 9 when comparing between methods)
  eco_max_k            = 10,    # Wu's max_k
  eco_partition_repeat = 100,   # Wu's partition_repeat (dev mode uses 30)
  eco_seed             = 123,   # Wu's set.seed(123) before consensus_partition

  # ---- METABRIC input (processed by Steven: genes x samples, linear scale, no NAs) ----
  metabric_file = "ref/metabric_linear.rds",

  # ---- Shared gene list (scRNA-METABRIC overlap, one gene symbol per line; tracked in git) ----
  common_genes_file = "resources/genes_common.txt",

  # ---- Quick test mode ----
  dev_mode = as.logical(Sys.getenv("DEV_MODE", "TRUE"))  # TRUE: tiny test run. FALSE: full run.
                              # Default TRUE; a full run sets DEV_MODE=FALSE in its sbatch, so
                              # this file never needs editing to switch.
)

# ---- Arm-dependent settings and output folders ----
arm_min_patients <- c(comparison = 2, reproduction = 1)
if (length(cfg$arm) != 1 || !cfg$arm %in% names(arm_min_patients))
  stop('cfg$arm must be "comparison" or "reproduction", not "', paste(cfg$arm, collapse = " "),
       '" (check the ARM environment variable)', call. = FALSE)
cfg$ref_min_patients <- arm_min_patients[[cfg$arm]]
cfg$ref_sampling     <- c(comparison = "cap", reproduction = "fraction")[[cfg$arm]]
cfg$out_dir    <- paste0("ref/pseudobulk_", cfg$arm)          # simulation outputs (git-ignored)
cfg$results_dir <- file.path("results", cfg$arm, "fractions")  # estimated fractions (small; committed)
rm(arm_min_patients)

# In dev mode, shrink everything and write to separate, git-ignored folders so test
# outputs never get mixed up with real ones.
if (cfg$dev_mode) {
  cfg$n_samples_per_fold <- 5
  cfg$cells_per_sample   <- 500
  cfg$ref_max_cells      <- 10   # small reference so MuSiC fits in memory while testing
                                 # ("cap" only; ref_fraction is the same in dev mode)
  cfg$out_dir            <- paste0(cfg$out_dir, "_dev")
  cfg$results_dir        <- file.path("ref/results_dev", cfg$arm)
}

# Scoring outputs: results/<arm>/{scores,agreement}/ (dev: ref/results_dev/<arm>/{scores,agreement}/)
arm_root <- if (cfg$dev_mode) cfg$results_dir else dirname(cfg$results_dir)
cfg$scores_dir    <- file.path(arm_root, "scores")
cfg$agreement_dir <- file.path(arm_root, "agreement")
rm(arm_root)

# One line naming the run; printed first by every script and copied into each report and log.
cfg$arm_line <- sprintf("Arm: %s | ref_min_patients = %d | %s", cfg$arm, cfg$ref_min_patients,
                        if (cfg$dev_mode) "DEV MODE" else "FULL RUN")
cat(cfg$arm_line, "\n")
