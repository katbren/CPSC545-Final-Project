# CPSC545-Final-Project

### Setup

MuSiC is a tool that came from GitHub and requires separate installation. Run the following:

```
conda env create -f environment.yml
conda activate decon
R -e 'remotes::install_github("xuranw/MuSiC@f21fe67f5670d5e9fca0ad7550abaae3423eb59c")'
R -e 'remotes::install_github("Danko-Lab/BayesPrism/BayesPrism@19052052a6f30833b27e2148294459b0ba2f923e", upgrade = "never", dependencies = FALSE)'
```

This should install v1.0.0 of MuSiC and v2.2.3 of BayesPrism at the commits used for this analysis.

### Same env as an Apptainer image (HPCs without conda, e.g. Fir)

`sbatch slurm/00_r_container.sbatch` builds `ref/containers/decon.sif` from `environment.yml`
(`env/decon.def`: micromamba + the same MuSiC commit as above + BayesPrism at a pinned commit).
`scripts/rscript.sh` then replaces `Rscript`. Rebuild after any change to `environment.yml`.
**HGNChelper is pinned to 0.8.16** in `environment.yml`: other versions map symbols differently and
would not reproduce `resources/genes_common.txt`.

`config.R` reads `DEV_MODE` from the environment (default `TRUE`); full runs pass
`sbatch --export=ALL,DEV_MODE=FALSE ...`. It also reads `ARM` (default `comparison`; or
`reproduction`), which sets `ref_min_patients` (2 / 1) and the output folders:
`ref/pseudobulk_<arm>[_dev]/` and `results/<arm>/fractions/` (dev: `ref/results_dev/<arm>/`).

### METABRIC prep (Steven)

Download (public, no account or token): `bash scripts/download_metabric.sh` fetches
https://datahub.assets.cbioportal.org/brca_metabric.tar.gz (the old `cbioportal-datahub.s3.amazonaws.com`
link returns 403), extracts the three needed files and checks their md5sums against our copy.

Raw METABRIC files (cBioPortal `brca_metabric`) go in `data/raw/metabric` (may be a link to your own
scratch space; override with `METABRIC_DIR`). Then, from the repo root: `sbatch slurm/01_prep_metabric.sbatch`.

Outputs: `ref/metabric_linear.rds` and `ref/metabric_log2.rds` (genes x samples), `resources/metabric_samples.txt`,
`resources/metabric_clinical.tsv`, `data/metabric_mixture_linear[_common].txt` (CIBERSORTx), and, when the scRNA
gene list is given (`SCRNA_GENES=...`), `resources/genes_common.txt` (tracked in git).

**Gene symbols:** both datasets go through `update_symbols()` in `scripts/utils_symbols.R` (HGNChelper,
built-in map); counts of symbols that merge are summed.

### CIBERSORTx (Steven)

Two sets of runs, both with Wu et al.'s CIBERSORTx settings (`slurm/02_cibersortx.sbatch`):

- **Reproduction (Aim 1)**, reference built as in Wu's code (`scripts/02_cibersortx_ref.R`: `celltype_subset`,
  cycling states merged -> 46 types, 15% of cells per type): `sbatch slurm/02_cibersortx.sbatch wu_fine`
  (and `wu_major`). Output `results/reproduction/fractions/metabric_cibersortx_wu[_major].csv`.
- **Method comparison**, same reference cells/labels/genes as every method (`config.R`):
  `sbatch --export=ALL,DEV_MODE=FALSE slurm/02b_cibersortx_compare_export.sbatch metabric|pseudobulk`, then
  `sbatch --export=ALL,DEV_MODE=FALSE slurm/02_cibersortx.sbatch cmp_metabric` / `cmp_fold<k>`.
  Output `<results_dir>/metabric_cibersortx.csv` and, once all folds are done, `pseudobulk_cibersortx.csv`.

Needs the CIBERSORTx Docker image as `ref/containers/cibersortx_fractions.sif`
(`apptainer pull ... docker://cibersortx/fractions:latest`) and `~/.cibersortx` with
`CIBERSORTX_USER=` / `CIBERSORTX_TOKEN=` (chmod 600).

### BayesPrism (Steven)

`scripts/run_bayesprism.R` (settings `bp_*` in `config.R`), same reference cells/labels/genes as every method.
Estimates are **UMI fractions**: score against `fold*_truth_umifrac.csv`.

```
sbatch --time=02:00:00 --cpus-per-task=8 --mem=32G slurm/04_bayesprism.sbatch pseudobulk   # dev test
sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch pseudobulk
sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch metabric
```

Outputs in `<results_dir>`: `<dataset>_bayesprism.csv` (final theta), `_initial.csv`, `_log.txt`.
`slurm/01b_sc_ref_pseudobulk.sbatch` builds `ref/wu_sc_raw.rds` and the dev + full pseudo-bulk on Steven's HPC.

### Scoring and method agreement (both)

Once a method's fractions are in `results/<arm>/fractions/`, re-run (repo root; light, seconds; on Fir use
`scripts/rscript.sh` in place of `Rscript`):

```
DEV_MODE=FALSE Rscript scripts/score_pseudobulk.R     # pseudo-bulk accuracy -> results/<arm>/scores/
DEV_MODE=FALSE Rscript scripts/metabric_agreement.R   # METABRIC agreement   -> results/<arm>/agreement/
```

Run them in that order (the agreement link plot uses the scores). Optional argument `comparison` or
`reproduction` overrides `ARM`.

- Only these exact names are scored: `pseudobulk_<method>.csv` and `metabric_<method>.csv`, method one of
  `nnls`, `music`, `music_allgene`, `cibersortx`, `bayesprism` (`cfg$methods`). Write them with
  `write_fractions()` (all 46 cell types as columns, rows sum to 1, pseudo-bulk sample IDs as in the truth files).
- Missing methods are skipped and listed in the logs (`score_pseudobulk_log.txt`, `metabric_agreement_log.txt`);
  other files such as `*_bayesprism_initial.csv` or `metabric_cibersortx_wu.csv` are logged as ignored.
- BayesPrism is scored against UMI fractions, every other method against cell fractions (`cfg$primary_truth`).
- With CIBERSORTx present, the link plot compares each method with CIBERSORTx; without it, with the mean of the
  other methods (the plot title says which).
- The scripts stop with a clear message on a column that is not an agreed cell type, pseudo-bulk sample IDs that
  differ from the truth, or NA/negative values.

METABRIC lineage shares (report Table 3; light): `DEV_MODE=FALSE Rscript scripts/lineage_composition.R`
-> `results/<arm>/agreement/metabric_lineage_means.csv` and `plots/lineage_composition.pdf`.

### Paper-style in-sample check (both)

Wu et al. checked CIBERSORTx on 26 whole-tumour pseudo-bulks with a reference built from the same tumours.
We deconvolve the same 26 whole-tumour pseudo-bulks twice: with the all-patient reference (in-sample, as the
paper) and with each tumour's fold reference (held out; the same references as the main benchmark). The
difference in r is the optimism of the in-sample design.

```
DEV_MODE=FALSE Rscript scripts/simulate_tumour_pseudobulk.R   # ref/pseudobulk_<arm>/tumours_*
DEV_MODE=FALSE Rscript scripts/run_nnls.R  tumour_insample     # and tumour_heldout
DEV_MODE=FALSE Rscript scripts/run_music.R tumour_insample     # and tumour_heldout
sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch tumour_insample   # and tumour_heldout
DEV_MODE=FALSE Rscript scripts/score_insample.R                -> results/<arm>/scores/insample_*
```

Outputs `<results_dir>/tumour_insample_<method>.csv` and `tumour_heldout_<method>.csv` (patient IDs as rows).
`score_insample.R` scores every method that has both files (43 testable types, r across the 26 tumours, the
paper's n), and skips the rest. CIBERSORTx needs exports of the same jobs (`make_jobs()` modes `tumour_insample`
/ `tumour_heldout` in `deconv_utils.R`).
