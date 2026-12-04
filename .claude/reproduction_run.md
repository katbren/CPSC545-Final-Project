# Task: paper-style reference sampling for the reproduction arm, then run the reproduction pipeline

Read `CLAUDE.md`, `scripts/config.R`, `scripts/deconv_utils.R`, `scripts/simulate_pseudobulk.R`,
`scripts/run_nnls.R` and `scripts/run_music.R` first. Work only inside this repo. Ask me before installing
anything. Stop at the two checkpoints below and wait for me.

## Background (from the paper's code, Swarbricklab-code/BrCa_cell_atlas,
## ecotypes/extract_sparse_matrix_for_celltype_signatures_from_barcode_list.snakemake.R)

Wu et al. built their reference by taking a random 15% of the cells of EACH cell type, pooled across
patients (not per patient), with `set.seed(123)`:

```r
set.seed(123)
df_sampled <- df_barcode_list %>% group_by(celltype) %>% sample_frac(0.15)
```

The reproduction arm should do the same. The comparison arm keeps our current per-patient cap and must
not change at all.

---

## Part 1: code changes

### config.R
```r
ref_sampling = if (cfg$arm == "reproduction") "fraction" else "cap",  # or set inside the arm block
ref_fraction = 0.15,   # paper
ref_seed     = 123,    # paper
```
Put these wherever the arm-specific settings already live; don't duplicate the arm logic. Dev mode keeps
the same fraction (it is already fast enough with fewer mixtures); if it isn't, tell me rather than changing it.

### deconv_utils.R → `select_reference_cells()`
- `"cap"`: unchanged, byte-for-byte the same behaviour as now.
- `"fraction"`: for each cell type, sample `ref_fraction` of that type's cells from the ALLOWED patients only,
  pooled across those patients, rounding like dplyr's `sample_frac` (round(n × fraction)).
  - Pseudo-bulk mode: allowed patients = that fold's reference patients. Seed = `ref_seed + k` for fold k.
  - METABRIC mode: allowed patients = all 26. Seed = `ref_seed` (exactly the paper's).
- Decide which cell types are included with the existing shared rule (`ref_min_patients`, `min_donor_cells`)
  BEFORE sampling, as now; then sample.
- After sampling, log a table per job: cell type, cells before, cells after, number of patients represented.
  Warn (don't stop) for any type with < 10 sampled cells or one that falls below MuSiC's patient minimum;
  run_music.R already drops types it can't use; make sure it logs which ones.

### How the arm and dev mode are chosen at run time
Check how the scripts pick `cfg$arm` and `cfg$dev_mode` now. If they can only be changed by editing
config.R, add an override via environment variables (`ARM=reproduction`, `DEV=1`), read in config.R, so a
driver script can run both without editing files. Command-line arguments the scripts already take
(e.g. `pseudobulk|metabric`) stay as they are.

### Regression check for the comparison arm
Before changing anything, copy the current comparison-arm DEV outputs (simulator + NNLS + MuSiC) to a temp
folder. After the change, re-run the comparison arm in dev mode and confirm the outputs are identical
(md5sum). Report the result. If anything differs, stop and tell me why.

---

## Part 2: driver script `scripts/run_reproduction.sh`

Runs, in order, stopping at the first failure (`set -euo pipefail`), from the repo root, with the `decon`
conda environment, writing one log per step under the arm's log/results folder:

1. `simulate_pseudobulk.R`        (ARM=reproduction)
2. `run_nnls.R pseudobulk`
3. `run_music.R pseudobulk`
4. `run_nnls.R metabric`
5. `run_music.R metabric`

Takes `DEV=1` to run everything in dev mode. Prints the elapsed time per step.

Also write `scripts/run_reproduction.slurm`: an sbatch wrapper that calls the driver with DEV unset.
Leave `--account`, `--partition`, `--time`, `--mem` and `--cpus-per-task` as clearly marked placeholders
with a comment; I'll fill them in. No `module load` lines unless the repo already uses them.

---

## Checkpoint 1 (stop and show me)
- The diff of config.R and deconv_utils.R.
- The comparison-arm regression check result.
- `DEV=1 bash scripts/run_reproduction.sh` output: the per-type sampling table for one fold and for METABRIC,
  any warnings, and confirmation that every output went to the reproduction-arm folders and nothing under
  the comparison-arm folders changed (list both folder trees with modification times).

## Checkpoint 2
Don't run the full pipeline yourself. Tell me the exact `sbatch` command and I'll submit it.