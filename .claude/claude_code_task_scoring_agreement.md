# Task: pseudo-bulk accuracy scoring + METABRIC method agreement

Read `CLAUDE.md`, `scripts/config.R`, `scripts/deconv_utils.R`, `scripts/simulate_pseudobulk.R`,
`scripts/run_nnls.R` and `scripts/run_music.R` first, and follow their conventions (here(), `cfg`,
`arm`, dev-mode paths, logs + sessionInfo). Check the actual output file names on disk before
hard-coding any path. Do NOT modify the simulator or the deconvolution scripts in this task.
Work only inside this repo. Ask me before installing any package.

Write two scripts:

1. `scripts/score_pseudobulk.R`  – accuracy of each method on held-out pseudo-bulk
2. `scripts/metabric_agreement.R` – how much the methods agree with each other on METABRIC

Both take the arm from `cfg$arm`, with an optional override: `Rscript scripts/<name>.R [comparison|reproduction]`.
Both must run when only some methods have results (Steven's CIBERSORTx / BayesPrism may not be in yet):
score whatever exists, and print clearly which methods were found and which were skipped.

---

## Config additions (`scripts/config.R`)

```r
methods            = c("nnls", "music", "music_allgene", "cibersortx", "bayesprism"),
# truth used for each method's PRIMARY score; anything not listed uses "cell"
primary_truth      = c(bayesprism = "umi"),
# Threshold 1 (paper-equivalent): the r needed for p < 0.05 (two-sided) at n = 26 tumours.
# Compute it in code, don't hard-code: t <- qt(0.975, n - 2); r <- t / sqrt(t^2 + n - 2)  (~0.388)
score_paper_n      = 26,
# Threshold 2 (ours): effect-size bar for 500 non-independent mixtures
score_r_strict     = 0.5,
# a type is testable only if it is present (true fraction > 0) in at least this many mixtures
score_min_present  = 20,
# paper reference values, printed next to our results (Wu et al. 2021, Extended Data Fig. 10a)
paper_n_reliable   = 32,
paper_median_r     = 0.64,
```

Output dirs follow the existing pattern: `results/<arm>/scores/` and `results/<arm>/agreement/`
(dev mode: under `ref/results_dev/<arm>/`).

---

## Script 1: `scripts/score_pseudobulk.R`

### Inputs
- Truth, per fold, from the simulator output dir for this arm: `fold<k>_truth_cellfrac.csv`,
  `fold<k>_truth_umifrac.csv` (and `fold<k>_sample_log.csv` if useful).
- Estimates: `pseudobulk_<method>.csv` in the arm's fractions dir, one per method.

### Alignment and checks (stop with a clear message on failure)
- Stack all folds; keep a `fold` column.
- Sample IDs must match exactly between truth and every estimate file (same set; reorder to match).
- Cell-type columns: use the truth's columns. A type missing from an estimate file = 0 for that method
  (log it). An estimate column not in the truth = error.
- Truth rows sum to 1 (tolerance 1e-6); estimate rows sum to ~1 (warn if off by >1e-3); no NA/negative.

### Metrics, per method × cell type × truth_type ("cell" and "umi")
Pool all mixtures across folds, then compute:
- `n_present` (true > 0), `mean_true`, `mean_est`
- Pearson r (main), Spearman rho
- RMSE, bias = mean(est − true) (signed: + means over-estimates)
- `r_fold_min`, `r_fold_median`, `n_folds_pass_strict`: r within each fold, to show spread
- `status`, one of:
  - `untestable` – truth problem: sd(true) == 0 or n_present < score_min_present. Not counted for or against the method.
  - `est_constant` – sd(est) == 0 (e.g. method always returns 0). Testable but FAILS both thresholds (r = NA).
  - `ok`
- `reliable_paper` = status ok & r ≥ r_crit(score_paper_n)
- `reliable_strict` = status ok & r ≥ score_r_strict

Mark `is_primary` = TRUE for the truth_type given by `primary_truth` (default "cell").
All summaries and plots use primary rows only; the other truth_type is kept as a sensitivity check
(it shows how much the cell- vs UMI-fraction choice matters).

### Per-sample metrics (this is the paper's other correlation)
For each method × mixture (primary truth only): Pearson r across cell types between true and estimated
composition, plus RMSE. The paper's script computes both per-sample and per-cell-type correlations, so
we report both.

### Summary table, one row per method
`n_types_testable`, `n_reliable_paper`, `n_reliable_strict`, `median_r_per_type`, `median_r_per_sample`,
`overall_RMSE`, plus the paper's values (32 types, 0.64) as reference columns.
Do this twice:
- `type_set = "own"`: each method's own testable types
- `type_set = "shared"`: only types that are testable for EVERY method found (fair comparison;
  matters in the reproduction arm, where MuSiC can't use 1-patient types)

### Plots (ggplot2; PDF)
- Heatmap: cell types (rows) × methods (cols), fill = Pearson r, mark cells passing paper (·) / strict (*)
  thresholds; grey for untestable, a distinct mark for est_constant.
- Per method: true vs estimated scatter, faceted by cell type, y = x line (multi-page PDF is fine).
- Boxplot of per-sample r by method.

### Outputs (`results/<arm>/scores/`)
`pseudobulk_per_type.csv`, `pseudobulk_per_fold.csv`, `pseudobulk_per_sample.csv`,
`pseudobulk_summary.csv`, `plots/…`, `score_pseudobulk_log.txt`, `sessionInfo.txt`.

### Self-test (always run, before scoring real methods)
Score the truth against itself: every `ok` type must give r = 1, RMSE = 0, bias = 0. Stop if not.

---

## Script 2: `scripts/metabric_agreement.R`

### Inputs
- `metabric_<method>.csv` in the arm's fractions dir for each method found. For CIBERSORTx this is the
  S-mode adjusted output, already in our standard format (Steven writes it with `write_fractions()`).
- Optional: `results/<arm>/scores/pseudobulk_per_type.csv` (for the link plot; skip that plot with a
  message if it doesn't exist yet).

### Alignment
Inner-join on tumour ID across all methods; log how many tumours each file had and how many were kept.
Same column rules as script 1.

### Metrics
- Per cell type × method pair: Pearson r and Spearman rho across tumours (both; the fractions are skewed
  and zero-heavy, so Spearman is the robustness check), and mean fraction for each method.
- Per cell type × method: `frac_zero` (share of tumours with estimate 0) and mean fraction, which shows
  sparsity differences (NNLS and CIBERSORTx tend to give many exact zeros).
- Per cell type: `median_pair_r` across all pairs; rank types from most to least discordant.
- Per tumour × method pair: Pearson r across cell types (whole-composition agreement); report the median per pair.
- If a pair has sd = 0 for a type, r = NA with a status column (same idea as script 1).

### Plots
- Heatmap: cell types × method pairs, fill = Pearson r, rows ordered by median_pair_r.
- Bar/dot plot of median_pair_r per type.
- **Link plot** (the key figure): one point per method × cell type, x = pseudo-bulk accuracy r (primary
  truth, from script 1), y = METABRIC agreement of that method with CIBERSORTx (if CIBERSORTx is absent,
  with the mean of the other methods; say which in the plot title). Dashed vertical lines at both
  thresholds. Label the most discordant types.

### Outputs (`results/<arm>/agreement/`)
`metabric_pairwise_per_type.csv`, `metabric_per_method_per_type.csv`, `metabric_type_ranking.csv`,
`metabric_per_tumour.csv`, `plots/…`, log + sessionInfo.

---

## Done when
- Both scripts run end-to-end in dev mode and on the full results for both arms, with whichever methods exist.
- Self-test passes. No silent drops: every skipped method, dropped tumour or zero-filled type is logged.
- Header comment in each script says what it measures and how to run it.
- Show me the summary tables and the log of the full comparison-arm run when finished.