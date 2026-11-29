#!/bin/bash
#SBATCH --job-name=csx_compare_export
#SBATCH --account=def-shallam
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --output=logs/%x_%j.out

# CIBERSORTx inputs for the method comparison (scripts/02b_cibersortx_ref_compare.R).
# Submit from the repo root:
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/02b_cibersortx_compare_export.sbatch metabric
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/02b_cibersortx_compare_export.sbatch pseudobulk
set -euo pipefail
MODE=${1:?usage: sbatch slurm/02b_cibersortx_compare_export.sbatch <metabric|pseudobulk>}
module load apptainer/1.3.5
export APPTAINERENV_DEV_MODE=${DEV_MODE:-TRUE}
scripts/rscript.sh scripts/02b_cibersortx_ref_compare.R "$MODE"
