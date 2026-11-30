## Notes from Steven (for Brennan, and Brennan's Claude Code)

Context: see CLAUDE.md. This note lists what Steven's side now provides, what was changed in
Brennan's files, and the open items that need Brennan. We work on different HPCs; each side keeps
its own data, but all paths are the same repo-relative paths (`data/raw/...`, `ref/...`).
On Steven's side some of these are git-ignored links into Steven's scratch space.

### 1. Files Steven provides (all paths as in config.R)

| File | What | Made by |
|---|---|---|
| `ref/metabric_linear.rds` | genes x samples, linear (2^x), 20,184 x 1,980 = `cfg$metabric_file`, passes `check_bulk()` | `scripts/01_prep_metabric.R` |
| `ref/metabric_log2.rds` | same, log2 as distributed | same |
| `ref/genes_common.txt` | 18,094 genes, METABRIC ∩ scRNA after symbol update (committed) | same, with `SCRNA_GENES` |
| `resources/metabric_samples.txt`, `resources/metabric_clinical.tsv` (tracked) | sample list used by every method; OS/DSS | same |

**To get `ref/metabric_*.rds` (300 MB, not in git):** `bash scripts/download_metabric.sh` (public cBioPortal
download, no token; checks md5sums against Steven's copy), then `Rscript scripts/01_prep_metabric.R` in the
`decon` env (HGNChelper 0.8.16). The sample list and clinical table are tracked in `resources/`.
Today's cBioPortal file has the same values as Steven's but 14 older gene symbols; none of the
affected genes are in `genes_common.txt`, so all deconvolution inputs match (details in the script).
Your `.rds` md5 will therefore differ from Steven's; that is expected. Do not regenerate `genes_common.txt`.

METABRIC: 1,980 tumours with expression + OS (Wu used 1,985). Symbols updated with
`scripts/utils_symbols.R` (HGNChelper, built-in map); 408 duplicate probes collapsed by mean in log2.

### 2. Changes made in Brennan's files (please check)

- `scripts/config.R`: **merged** with `config_new.R`. `config_new.R` was a superset of `config.R`
  (only comments differed), so the new file was taken as is. Two additions:
  - `dev_mode = as.logical(Sys.getenv("DEV_MODE", "TRUE"))`. The default is still TRUE. A full run passes
    `DEV_MODE=FALSE` from its sbatch, so the file never has to be edited to switch.
  - a `bp_*` block (BayesPrism settings, vignette defaults).
  `config_new.R` is now redundant and can be deleted.
- `scripts/run_music.R`, `scripts/run_nnls.R`: header comments only (`common_genes.txt` -> `genes_common.txt`).
- `deconv_utils.R`, `simulate_pseudobulk.R`: **not changed**.

### 3. Needs Brennan

1. **Gene symbols in `load_sc()` (bug for METABRIC mode).** `genes_common.txt` holds *updated* HGNC
   symbols, but `load_sc()` keeps the original scRNA symbols. `run_nnls.R` / `run_music.R` then
   intersect the two, so every scRNA gene that HGNChelper renames (e.g. MARCH1 -> MARCHF1,
   SEPT7 -> SEPTIN7) is silently dropped. Proposed fix, in `load_sc()` right after reading:
   ```r
   source(here("scripts", "utils_symbols.R"))
   counts <- Matrix::fac2sparse(factor(update_symbols(rownames(counts)))) %*% counts  # sums the 67 collisions
   ```
   Pseudo-bulk mixtures are built from the original symbols. So either update the bulk rownames
   the same way (`rowsum(bulk, update_symbols(rownames(bulk)))`), or apply the fix in the simulator too.
   `run_bayesprism.R` and `02b_cibersortx_ref_compare.R` already do this locally, so they are
   unaffected. If `load_sc()` gets the fix, those local copies become no-ops.
2. **HGNChelper must be 0.8.16** in the `decon` env (`packageVersion("HGNChelper")`). Versions use
   different HGNC tables: 0.8.15 updates 677 METABRIC symbols instead of 791 and gives 20,186 genes,
   so `genes_common.txt` would not reproduce.
3. **Cell-type decisions: done in Brennan's 2bc89d8** (46 types; comparison arm 45 on METABRIC via
   `ref_min_patients = 2`; Option B in the simulator). Two additions from Steven:
   - Fig. 8a shows 46 states (SIGLEC1 included), so 46 matches the paper; the legend's "45" looks
     like a typo. The earlier idea that Wu dropped SIGLEC1 is withdrawn.
   - Wu's Methods move every cancer cell with proliferation score > 0 into Cycling. GEO's
     "Cancer Cycling" label already is that assignment (93.6% agreement with an 11-gene z-scored
     score > 0, Steven's `ref/checks/cycling_score.R`), so merging the labels is enough.
   - Dev check on Fir (2026-11-29, comparison arm): labels 46; simulator 43/46 testable, fold 1
     excludes FCGR3A + GZMK, fold 2 SIGLEC1; references exclude 3/1/1/1/1 types, as expected.
     `md5sum ref/pseudobulk_comparison_dev/patient_folds.csv` = 2d5f959bdd257a73d5d895afa9f80f95,
     `fold1_truth_cellfrac.csv` = b8069b052c4e946b6a18708074877f78. Please compare with yours.

4. **Stacking folds in `run_nnls.R` (likely bug, full mode).** `do.call(rbind, all_frac)` stacks
   per-fold matrices whose columns are that fold's *reference* types, and these differ between folds.
   For example, SIGLEC1 is absent from the reference of the fold that holds its only patient. `rbind` then fails ("number of columns of matrices
   must match"), or with equal counts but a different order it would silently misalign.
   BayesPrism hit exactly this. Fix: pad each fold to all `sc$cell_types` (0) before `rbind`.
   `run_bayesprism.R` has a 4-line `pad()` that could move into `deconv_utils.R`. `run_music.R`
   probably needs the same.
5. **Check that the simulator gives identical folds on both HPCs.** Steven ran
   `simulate_pseudobulk.R` (dev and full) here with the same seed. Please compare
   `md5sum ref/pseudobulk*/patient_folds.csv ref/pseudobulk*/fold1_truth_cellfrac.csv` with ours.

### 4. Steven's methods: outputs (agreed format, via `write_fractions()`)

| Method | Files in `cfg$results_dir` | Fractions of | Score against |
|---|---|---|---|
| CIBERSORTx (comparison) | `metabric_cibersortx.csv`, `pseudobulk_cibersortx.csv` (+ `_qc.csv`) | cells | `_truth_cellfrac.csv` |
| BayesPrism | `metabric_bayesprism.csv`, `pseudobulk_bayesprism.csv` (+ `_initial.csv`, `_log.txt`) | UMIs | `_truth_umifrac.csv` |
| CIBERSORTx (Wu reproduction) | `results/fractions/metabric_cibersortx_wu[_major].csv` (46 / 9 types, Wu's labels, as Fig. 8a) | cells | n/a (METABRIC only) |

- Both comparison methods use `load_sc`, `select_reference_cells` and `make_jobs`. They therefore
  get the same reference cells per fold (fold k: other folds' patients only, seed `cfg$seed + k`)
  and the same genes.
- CIBERSORTx uses Wu's settings. S-mode batch correction is used for METABRIC only.
- The CIBERSORTx runs are waiting on Steven's CIBERSORTx token.

### 5. Environment: one shared env

Steven now runs **your `decon` env** (`environment.yml`), built as an Apptainer image because Fir
discourages conda on the host (`env/decon.def`, `slurm/00_r_container.sbatch`, `scripts/rscript.sh`),
so both sides have identical package versions.

**`environment.yml` additions (please re-create or update your env):** `r-hgnchelper=0.8.16`,
`r-data.table=1.18.6.1`, `bioconductor-scran=1.38.1`, `r-nmf=0.21.0`, `r-snowfall=1.84_6.3`,
`r-gplots=3.3.0`. Also install BayesPrism from GitHub at a pinned commit, the same way as MuSiC
(README "Setup" has the line).

Note: MuSiC's dependency MCMCpack is not in `environment.yml`. `install_github` fetches it from
CRAN, so its version depends on the install date. Consider adding `r-mcmcpack` to the yml.
