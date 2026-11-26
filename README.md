# CPSC545-Final-Project

### Setup

MuSiC is a tool that came from GitHub and requires separate installation. Run the following:

```
conda env create -f environment.yml
conda activate decon
R -e 'remotes::install_github("xuranw/MuSiC@f21fe67f5670d5e9fca0ad7550abaae3423eb59c")'
```

This should install v1.0.0 of MuSiC at the specified commit used to initially run this analysis.

### METABRIC prep (Steven)

Raw METABRIC files (cBioPortal `brca_metabric`) go in `~/scratch/cpsc545/raw/metabric`
(override with `METABRIC_DIR`):

```
mkdir -p ~/scratch/cpsc545/raw/metabric && cd ~/scratch/cpsc545/raw/metabric
for f in data_clinical_patient.txt data_clinical_sample.txt data_mrna_illumina_microarray.txt; do
  curl -sSLO "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/brca_metabric/$f"; done
```

Then, from the repo root: `sbatch slurm/01_prep_metabric.sbatch`. Outputs go to `data/` (samples list,
clinical table, linear mixture for CIBERSORTx, log2/linear `.rds`).

**Gene symbols:** both datasets should go through `update_symbols()` in `scripts/utils_symbols.R`
(HGNChelper, built-in map). Put the scRNA gene list at `ref/scrna_genes.txt` (or set `SCRNA_GENES`)
and rerun step 01 to write `ref/genes_common.txt`.
