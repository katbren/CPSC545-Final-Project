#!/bin/bash
#SBATCH --job-name=prep_metabric
#SBATCH --account=def-shallam
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out

# Submit from the repo root:  sbatch slurm/01_prep_metabric.sbatch
set -euo pipefail
module load StdEnv/2023 r/4.4.0
Rscript scripts/01_prep_metabric.R
