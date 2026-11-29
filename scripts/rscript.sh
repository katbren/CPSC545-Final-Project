#!/bin/bash
# scripts/rscript.sh — run Rscript inside the `decon` env image
# (ref/containers/decon.sif = environment.yml + MuSiC + BayesPrism; built by slurm/00_r_container.sbatch).
# Usage (repo root):  scripts/rscript.sh scripts/<name>.R [args]   — same arguments as Rscript.
# Fir binds /scratch by default, so the links data/raw, ref/cibersortx and ref/containers resolve.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
command -v apptainer >/dev/null || module load apptainer/1.3.5
exec apptainer exec --cleanenv --pwd "$ROOT" "$ROOT/ref/containers/decon.sif" Rscript "$@"
