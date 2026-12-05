#!/bin/bash
#SBATCH --job-name=ecotypes
#SBATCH --account=def-shallam
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out

# Ecotypes + survival for one method's METABRIC fractions (scripts/ecotypes.R).
# Submit from the repo root:
#   sbatch --export=ALL,DEV_MODE=FALSE,ARM=reproduction slurm/06_ecotypes.sbatch cibersortx_wu
#   sbatch --export=ALL,DEV_MODE=FALSE,ARM=comparison   slurm/06_ecotypes.sbatch bayesprism
set -euo pipefail
METHOD=${1:?usage: sbatch slurm/06_ecotypes.sbatch <method>   (results/<arm>/fractions/metabric_<method>.csv)}
module load apptainer/1.3.5
scripts/rscript.sh scripts/ecotypes.R "$METHOD"
