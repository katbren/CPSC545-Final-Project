#!/bin/bash
#SBATCH --job-name=dev_check
#SBATCH --account=def-shallam
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out

# Brennan's scripts/dev_check.sh (labels -> simulator -> NNLS -> MuSiC, dev mode) on Fir,
# with `Rscript` pointed at the decon image (scripts/rscript.sh).
# Submit from the repo root:
#   sbatch slurm/05_dev_check.sbatch                          # comparison arm
#   sbatch --export=ALL,ARM=reproduction slurm/05_dev_check.sbatch
set -euo pipefail
module load apptainer/1.3.5
ROOT=$(pwd)
shim=${SLURM_TMPDIR:-/tmp}/rscript_shim; mkdir -p "$shim"
printf '#!/bin/bash\nexec "%s/scripts/rscript.sh" "$@"\n' "$ROOT" > "$shim/Rscript"; chmod +x "$shim/Rscript"
export PATH="$shim:$PATH"
echo "== ARM=${ARM:-comparison} $(date)"
bash scripts/dev_check.sh
