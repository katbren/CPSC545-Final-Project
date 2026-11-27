## Context

Course project (see CLAUDE.md): we test whether the Wu et al. 2021 breast cancer ecotypes change when the deconvolution method changes. All data is public. Work only inside this repository; do not read, list or search anything outside it. R env: conda env `decon`. Run scripts from the repo root with `Rscript`. We are on an HPC: do not run heavy jobs on the login node; ask me if unsure.

The pseudo-bulk simulator has already been run in dev mode, so `ref/pseudobulk_dev/` contains `patient_folds.csv` and `fold1..5_bulk.rds` / `_truth_cellfrac.csv` / `_truth_umifrac.csv`. There is no METABRIC file or shared gene list yet (`ref/metabric_linear.rds`, `ref/common_genes.txt`), so only pseudo-bulk mode can be tested now.

## New and updated files (provided to me; I will place them)

- `scripts/config.R` (UPDATED: new settings for reference size, NNLS, MuSiC, METABRIC path, results folder)
- `scripts/deconv_utils.R` (NEW: shared helpers)
- `scripts/run_nnls.R` (NEW)
- `scripts/run_music.R` (NEW)

## What to do

1. **config.R:** the repo's current `scripts/config.R` may contain changes made since the version I was given. Compare the two (`git diff` against the new file, or show me both) and MERGE: keep any existing changes, add the new settings. Show me the merged file before saving it. Do not modify `scripts/simulate_pseudobulk.R`.
2. Read `deconv_utils.R`, `run_nnls.R` and `run_music.R`, including the header comments. Review them against the design spec below and report anything that does not match, or any bug, before changing code.
3. Check the installed MuSiC interface: `Rscript -e 'library(MuSiC); print(packageVersion("MuSiC")); print(args(music_prop))'`. Confirm `music_prop` accepts `bulk.mtx`, `sc.sce`, `clusters`, `samples`, `select.ct`, and returns `Est.prop.weighted` and `Est.prop.allgene`. If not, tell me what differs.
4. With `dev_mode = TRUE`, run:
   `Rscript scripts/run_nnls.R pseudobulk`
   then
   `Rscript scripts/run_music.R pseudobulk`
   For MuSiC, report peak memory if you can (e.g. `/usr/bin/time -v`). If either fails, diagnose and propose the smallest fix; show me the change before applying it.
5. When both run, report:
   - the contents of both log files in `ref/results_dev/`;
   - a quick sanity check (do not save a new script for this; run it inline): for each method (nnls, music, music_allgene), the mean absolute error against `fold*_truth_cellfrac.csv` pooled over all samples, and the correlation between the estimated and true fraction of the most abundant 5 cell types. Dev mode has only 25 small samples, so this is only to confirm the outputs are sensible (e.g. not all zeros, not all one type), NOT a result.
6. Do NOT run METABRIC mode, do NOT switch off dev mode, and do NOT change any setting in config.R beyond the merge in step 1, unless I ask.

## Design spec

**Shared (deconv_utils.R)**
- `load_sc(cfg)`: load `cfg$sc_rds`; apply `cfg$merge_map` (names = old label, values = new) and `cfg$drop_types` to `cfg$label_col`; add `label`, `patient`, `subtype` columns. Same rules as the simulator.
- `select_reference_cells(meta, patients, cfg, seed)`: cells from the given patients only, at most `cfg$ref_max_cells` per patient per cell type, random with a fixed seed. Same inputs -> same cells for every method.
- `make_jobs(mode, cfg, all_patients)`: pseudobulk -> one job per fold; fold k's reference uses ONLY patients NOT in fold k (from `patient_folds.csv`); seed = `cfg$seed + k`. metabric -> one job, all patients, seed = `cfg$seed`.
- Genes used = genes in both the single-cell data and the bulk matrix, further restricted to `cfg$common_genes_file` when it exists (required in METABRIC mode).
- `check_bulk()`: stop on missing names, duplicated genes, NAs, negative values; warn if max < 30 (looks log-scale).
- `write_fractions()`: rows = samples, columns = ALL cell types (types a method could not estimate = 0), rows must sum to 1 (NA rows allowed but warned).

**NNLS (run_nnls.R)**
- Profiles per cell type from the reference cells: average RAW counts per cell (used for the fit) and average CPM per cell (CPM computed on all genes; used for marker ranking).
- Markers per type: rank genes by (CPM in type + 1) / (CPM in next-highest type + 1); require CPM in type >= `cfg$nnls_min_cpm` and ratio > 1; keep top `cfg$nnls_n_markers`. Union across types.
- Fit `nnls::nnls(A = profiles[markers, ], b = bulk[markers, sample])` per sample; optional per-gene rescaling if `cfg$nnls_scale_genes`. Fractions = coefficients / their sum.
- Estimates are fractions of CELLS (score against `_truth_cellfrac.csv`).
- Outputs: `<dataset>_nnls.csv`, `<dataset>_nnls_markers.csv`, `<dataset>_nnls_log.txt` in `cfg$results_dir`.

**MuSiC (run_music.R)**
- Reference = SingleCellExperiment with `counts` assay and colData `cellType`, `sampleID` (patient).
- Include only cell types present in >= `cfg$music_min_patients` reference patients with >= `cfg$min_donor_cells` cells each; the rest are written as 0 and logged.
- Save `Est.prop.weighted` as `<dataset>_music.csv` and `Est.prop.allgene` as `<dataset>_music_allgene.csv`; log to `<dataset>_music_log.txt`.
- Estimates are fractions of CELLS.