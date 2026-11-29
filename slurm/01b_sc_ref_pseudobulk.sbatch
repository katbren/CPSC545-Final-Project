#!/bin/bash
#SBATCH --job-name=sc_ref_pseudobulk
#SBATCH --account=def-shallam
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --output=logs/%x_%j.out

# Brennan's shared scRNA object and pseudo-bulk mixtures, built on this HPC
# (fixed seed in config.R -> same folds and mixtures as on Brennan's side).
#   ref/wu_sc_raw.rds          scripts/build_scRNA_ref.R      (skipped if it exists)
#   ref/pseudobulk_<arm>_dev/  scripts/simulate_pseudobulk.R  with DEV_MODE=TRUE
#   ref/pseudobulk_<arm>/      scripts/simulate_pseudobulk.R  with DEV_MODE=FALSE
#   <arm> = ARM env var (default "comparison"; see scripts/config.R)
# Submit from the repo root:  sbatch slurm/01b_sc_ref_pseudobulk.sbatch
set -euo pipefail
module load apptainer/1.3.5
[ -s ref/wu_sc_raw.rds ] || scripts/rscript.sh scripts/build_scRNA_ref.R
for dm in TRUE FALSE; do
  echo "== simulate_pseudobulk DEV_MODE=$dm $(date)"
  APPTAINERENV_DEV_MODE=$dm scripts/rscript.sh scripts/simulate_pseudobulk.R
done
echo "== done $(date)"
