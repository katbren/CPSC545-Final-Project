#!/bin/bash
# scripts/run_reproduction.slurm
# Full (non-dev) reproduction-arm run of scripts/run_reproduction.sh as a batch job.
# Submit from the repo root:   sbatch scripts/run_reproduction.slurm
# Logs: logs/<job name>_<job id>.out, plus per-step logs in logs/reproduction/.
#
# >>> FILL IN the five placeholders below (FILL_ME) before submitting. <<<
#SBATCH --job-name=reproduction
#SBATCH --time=48:00:00          # FILL IN: walltime, e.g. 48:00:00
#SBATCH --mem=196G              # FILL IN: memory, e.g. 64G
#SBATCH --cpus-per-task=16    # FILL IN: CPUs
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
unset DEV          # full run (DEV_MODE=FALSE)
bash scripts/run_reproduction.sh
