#!/bin/bash
#SBATCH --job-name=decon_container
#SBATCH --account=def-shallam
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out

# One-time setup: the shared conda env `decon` (environment.yml) as an Apptainer image,
# so Steven's side runs the exact same package versions as Brennan's conda env.
# Submit from the repo root:  sbatch slurm/00_r_container.sbatch
#   image  ref/containers/decon.sif   (env/decon.def; rebuilt when environment.yml or the def changes)
# Scripts then run through scripts/rscript.sh instead of Rscript.
set -euo pipefail
module load apptainer/1.3.5
SIF=ref/containers/decon.sif
export APPTAINER_CACHEDIR=$PWD/ref/containers/.cache
export APPTAINER_TMPDIR=${SLURM_TMPDIR:-$PWD/ref/containers/.tmp}
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

if [ ! -s "$SIF" ] || [ env/decon.def -nt "$SIF" ] || [ environment.yml -nt "$SIF" ]; then
  echo "== build from env/decon.def $(date)"
  apptainer build --fakeroot --force "$SIF.part" env/decon.def
  mv "$SIF.part" "$SIF"
fi
scripts/rscript.sh -e 'cat(R.version.string, "\n")
  for (p in c("data.table", "HGNChelper", "dplyr", "here", "Matrix", "NMF", "scran", "MuSiC", "BayesPrism", "cola", "skmeans", "survival"))
    cat(p, as.character(packageVersion(p)), "\n")'
echo "== done $(date)"
