#!/bin/bash
#SBATCH --job-name=bayesprism
#SBATCH --account=def-shallam
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=192G
#SBATCH --output=logs/%x_%j.out

# BayesPrism on pseudo-bulk folds or METABRIC (scripts/run_bayesprism.R).
# Submit from the repo root:
#   sbatch --time=02:00:00 --cpus-per-task=8 --mem=32G slurm/04_bayesprism.sbatch pseudobulk   # dev test
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch pseudobulk                   # full
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/04_bayesprism.sbatch metabric                     # full
# DEV_MODE (default TRUE) is read by scripts/config.R.
set -euo pipefail
MODE=${1:?usage: sbatch slurm/04_bayesprism.sbatch <pseudobulk|metabric>}
module load apptainer/1.3.5
export APPTAINERENV_DEV_MODE=${DEV_MODE:-TRUE}
export APPTAINERENV_SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-1}
echo "== BayesPrism $MODE DEV_MODE=$APPTAINERENV_DEV_MODE cores=$APPTAINERENV_SLURM_CPUS_PER_TASK $(date)"
scripts/rscript.sh scripts/run_bayesprism.R "$MODE"
echo "== done $(date)"
