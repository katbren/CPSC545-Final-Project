# DATA USAGE POLICY

Public data only. Do not read, view, edit, list, or search outside this directory. You can explicitly work in this directory only.

Do not use any CLI commands or tools, or your own built in functionality to do the aforementioned tasks.

# Project: Do deconvolution choices change the Wu et al. 2021 breast cancer ecotypes?

Course final project (Brennan and Steven). All data is public. Work only inside this repository; never read, list or search outside it.

## Question
Wu et al. 2021 (Nat Genet) deconvolved METABRIC bulk tumours with CIBERSORTx, using their single-cell atlas (26 patients) as the reference, then clustered the cell-type fractions into nine "ecotypes" with different survival. We hold the reference and the clustering fixed and swap only the deconvolution method (CIBERSORTx, MuSiC, BayesPrism, NNLS), then ask whether ecotype assignments and survival results change. Accuracy is checked on pseudo-bulk mixtures with known fractions.

## Repo layout
- `scripts/` : all code. `scripts/config.R` holds every shared setting; scripts `source()` it.
- `data/` : raw downloads (git-ignored). `ref/` : processed objects and outputs (git-ignored).
- `resources/` : small shared inputs that must be identical on both HPCs (tracked), e.g. `genes_common.txt`.
- Never commit anything in `data/`, `ref/` or `logs/` (only `logs/.gitkeep` is tracked, so sbatch logs have a folder).

## Environment and running
- Conda env `decon` (`environment.yml`; MuSiC installed from GitHub, commit in README).
- Run scripts from the repo root: `Rscript scripts/<name>.R`. Paths use the `here` package.
- HPC: no heavy jobs on the login node.
- New scripts default to `dev_mode = TRUE` (small, fast test run) in `config.R`.

## Pipeline (in order)
1. `scripts/download_scRNA.sh` : downloads GEO GSE176078 counts into `data/raw/wu2021/`, verifies checksum.
2. `scripts/build_scRNA_ref.R` : loads counts + metadata, checks them, saves `ref/wu_sc_raw.rds`.
3. `scripts/simulate_pseudobulk.R` : patient folds + pseudo-bulk mixtures with true fractions (`ref/pseudobulk_<arm>[_dev]/`).
4. (next) NNLS and MuSiC on pseudo-bulk and METABRIC; scoring; method agreement.

## Key rules
- Pseudo-bulk for fold k must be deconvolved with a reference built ONLY from the other folds' patients.
- All methods use the same shared gene list (`resources/genes_common.txt`, the scRNA-METABRIC overlap).
- Fraction outputs: one CSV per method and dataset, samples as rows, cell types as columns (agreed names), rows summing to 1.
- Score BayesPrism against UMI fractions (`*_truth_umifrac.csv`); other methods against cell fractions.

## Decisions (agreed by Brennan and Steven; change only together)
1. Cell types: `label_col = "celltype_subset"` (49 labels). `merge_map` merges "Cycling_Myeloid",
   "Cancer Cycling", "Cycling PVL", "T_cells_c11_MKI67" -> "Cycling"; `drop_types` is empty.
   Result: 46 types (Wu et al. Extended Data Fig. 10a,b).
2. Rare types, "Option B" (`simulate_pseudobulk.R`): a type may appear in fold k's pseudo-bulk only
   if >= 1 fold-k test patient AND >= `ref_min_patients` fold-k training patients each have
   >= `min_donor_cells` cells of it. Checked before saving; the report lists never-testable types
   and per-fold exclusions (expected never testable: SIGLEC1 macrophages, CD8+_GZMK T cells,
   FCGR3A monocytes -> 43 testable).
3. Settings: `n_folds = 5`, `seed = 2026`, `min_donor_cells = 5`; `dev_mode` defaults to TRUE
   (env var `DEV_MODE`; full runs set `DEV_MODE=FALSE`).
6. Two arms, `cfg$arm` (env var `ARM`): "comparison" (default; `ref_min_patients = 2`; all methods
   share identical types, 45 on METABRIC) and "reproduction" (Wu's 46 types, `ref_min_patients = 1`,
   CIBERSORTx reproduction). Every reference built by `deconv_utils.R` includes a type only if
   >= `ref_min_patients` reference patients each have >= `min_donor_cells` cells; excluded types are
   written as 0 and logged. Outputs: `ref/pseudobulk_<arm>[_dev]/`, `results/<arm>/fractions/`
   (dev: `ref/results_dev/<arm>/`).
- Still open: reference subsampling (`ref_max_cells` per patient per type, vs Wu's random 15% per type).

## When asked "what does this script do?"
Read the header comment block at the top of the script first; it states purpose, inputs, how to run, and outputs.