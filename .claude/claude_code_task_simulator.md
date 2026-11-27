# Task for Claude Code: set up and test the pseudo-bulk simulator

Paste everything below the line into Claude Code, started from the repository root.

---

## Context

This repo is a course project: we test whether the breast cancer "ecotypes" from Wu et al. 2021 (Nat Genet) stay the same when the deconvolution method changes (CIBERSORTx, MuSiC, BayesPrism, NNLS). All data is public. Work only inside this repository; do not read, list or search anything outside it.

- R environment: conda env `decon` (activate with `conda activate decon`). Run R scripts from the repo root with `Rscript`. Paths in scripts use the `here` package.
- Input: `ref/wu_sc_raw.rds`, made by `scripts/build_scRNA_ref.R`. It is a list with `$counts` (genes x cells sparse matrix of raw UMI counts, 29,733 x 100,064) and `$meta` (one row per cell; columns include `orig.ident` = patient, 26 levels; `subtype` = 3 levels; `celltype_major`/`celltype_minor`/`celltype_subset` = 9/29/49 levels).
- `data/` and `ref/` are git-ignored. Never commit anything inside them.
- We are on an HPC. Do not run heavy jobs on the login node; ask me first if you need to.

## What to do

1. Two files have been added: `scripts/config.R` (shared settings) and `scripts/simulate_pseudobulk.R` (the simulator). Read both, including the header comments.
2. Review the simulator against the design spec below. Report any place where the code does not match the spec, or any bug you find. Explain before changing anything.
3. With `dev_mode = TRUE` in `scripts/config.R` (the default), run:
   `Rscript scripts/simulate_pseudobulk.R`
4. If it errors, diagnose the cause and propose the smallest fix. Show me the change before applying it.
5. When it runs cleanly, summarise: the fold table, each fold's test patients and number of cell types present, and which cell types are missing from which folds (and why, using patients-per-type counts).
6. Do NOT switch to `dev_mode = FALSE` or run the full simulation unless I ask.

## Design spec (what the simulator must do)

- Read all settings from `scripts/config.R` (`cfg` list). Nothing hard-coded that belongs there.
- Labels: use `cfg$label_col`; merge labels via `cfg$merge_map` (names = old, values = new); remove `cfg$drop_types`. Both are empty for now.
- Folds: split patients into `cfg$n_folds` folds, balanced across `subtype` (sort by subtype, random within subtype, deal folds round-robin). Save `patient_folds.csv`.
- Each simulated sample, for fold k, uses ONLY fold k's patients ("test patients"):
  - A cell type is available if at least one test patient has >= `cfg$min_donor_cells` cells of it.
  - Pick one test patient at random as the template; fractions = Dirichlet(alpha x template's proportions), restricted to available types, alpha = `cfg$dirichlet_alpha`.
  - Cell counts per type from a multinomial draw totalling `cfg$cells_per_sample`.
  - All cells of a given type come from ONE randomly chosen donor among the test patients that can supply it; sample with replacement only if the donor has too few cells.
  - Bulk profile = sum of the chosen cells' raw counts (all genes; gene subsetting happens later).
  - Truth saved two ways: fraction of cells, and fraction of UMIs, per type.
- Self-checks before saving each fold: both fraction tables sum to 1 per sample; bulk column totals equal the chosen cells' total UMIs; every donor patient is a test patient of that fold.
- Outputs per fold in `cfg$out_dir`: `foldk_bulk.rds`, `foldk_truth_cellfrac.csv`, `foldk_truth_umifrac.csv`, `foldk_sample_log.csv`; plus `sessionInfo.txt`.
- Fixed seed (`cfg$seed`) so runs are reproducible. Dev mode writes to `ref/pseudobulk_dev/`.