#!/bin/bash
#SBATCH --job-name=compare_distributions
#SBATCH --account=def-shallam
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --output=logs/%x_%j.out

# Pseudo-bulk vs METABRIC: composition and marker-gene behaviour (scripts/compare_distributions.R).
# Submit from the repo root:
#   sbatch --export=ALL,DEV_MODE=FALSE slurm/07_compare_distributions.sbatch
set -euo pipefail
module load apptainer/1.3.5
scripts/rscript.sh scripts/compare_distributions.R
