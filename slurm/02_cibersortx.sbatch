#!/bin/bash
#SBATCH --job-name=cibersortx
#SBATCH --account=def-shallam
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --output=logs/%x_%j.out

# One CIBERSORTx run. Submit from the repo root:
#   Reproduction of Wu et al. (Aim 1; reference built by 02_cibersortx_ref.R):
#     sbatch slurm/02_cibersortx.sbatch wu_fine      # 46 types
#     sbatch slurm/02_cibersortx.sbatch wu_major     # 9 types
#   Method comparison (inputs from 02b_cibersortx_ref_compare.R, run that first):
#     sbatch slurm/02_cibersortx.sbatch cmp_metabric
#     sbatch slurm/02_cibersortx.sbatch cmp_fold1    # ... cmp_fold5
#   In-sample check (inputs from 02b ... tumour_insample / tumour_heldout):
#     sbatch --export=ALL,DEV_MODE=FALSE slurm/02_cibersortx.sbatch cmp_tumours_insample   # and cmp_tumours_fold1..5
#   Reproduction-arm pseudo-bulk (inputs from ARM=reproduction 02b ... pseudobulk):
#     sbatch --export=ALL,ARM=reproduction,DEV_MODE=FALSE slurm/02_cibersortx.sbatch rep_fold1   # ... rep_fold5
# Wu's settings (ecotypes/run_docker_cibersortx.sh): signature G.min 300,
# G.max 500, q 0.01, filter FALSE, k.max 999, replicates 5, sampling 0.5,
# fraction 0.75; fractions perm 0, relative, QN FALSE, S-mode batch correction
# for METABRIC (none for pseudo-bulk, as Wu).
# Needs ~/.cibersortx (chmod 600):  CIBERSORTX_USER=<email>  CIBERSORTX_TOKEN=<token>
set -euo pipefail
RUN=${1:?usage: sbatch slurm/02_cibersortx.sbatch <wu_fine|wu_major|cmp_metabric|cmp_foldK|rep_foldK|cmp_tumours_insample|cmp_tumours_foldK>}
WORK=ref/cibersortx/$RUN            # ref/cibersortx is a git-ignored link to scratch
SIF=ref/containers/cibersortx_fractions.sif
[ -r "$HOME/.cibersortx" ] || { echo "missing ~/.cibersortx"; exit 1; }
source "$HOME/.cibersortx"
: "${CIBERSORTX_USER:?}" "${CIBERSORTX_TOKEN:?}"

module load apptainer/1.3.5
export APPTAINERENV_DEV_MODE=${DEV_MODE:-TRUE}   # read by config.R (cmp_*/rep_* runs)
mkdir -p "$WORK/data" "$WORK/sig" "$WORK/fractions"
WORK=$(readlink -f "$WORK")

case $RUN in
  wu_fine|wu_major)
    [ -s "$WORK/data/refsample.txt" ] || scripts/rscript.sh scripts/02_cibersortx_ref.R "${RUN#wu_}" "$WORK/data"
    cp data/metabric_mixture_linear_common.txt "$WORK/data/mixture.txt"
    SMODE=TRUE ;;
  cmp_metabric) SMODE=TRUE ;;
  cmp_fold*|rep_fold*|cmp_tumours_*|rep_tumours_*) SMODE=FALSE ;;   # scRNA-derived pseudo-bulk: no platform shift
  *) echo "unknown run $RUN"; exit 1 ;;
esac
for f in refsample.txt mixture.txt; do
  [ -s "$WORK/data/$f" ] || { echo "missing $WORK/data/$f"; exit 1; }
done

csx() {  # csx <outdir> <args...>
  local out=$1; shift
  apptainer run --cleanenv --pwd /src \
    --bind "$WORK/data:/src/data,$out:/src/outdir" "$SIF" \
    --username "$CIBERSORTX_USER" --token "$CIBERSORTX_TOKEN" "$@"
}

SIG=CIBERSORTx_refsample_inferred_phenoclasses.CIBERSORTx_refsample_inferred_refsample.bm.K999.txt
if [ ! -s "$WORK/sig/$SIG" ]; then
  echo "== signature matrix $(date)"
  csx "$WORK/sig" --refsample refsample.txt --single_cell TRUE \
    --G.min 300 --G.max 500 --q.value 0.01 --filter FALSE --k.max 999 \
    --remake TRUE --replicates 5 --sampling 0.5 --fraction 0.75 --verbose TRUE
fi
cp "$WORK/sig/$SIG" "$WORK/data/sigmatrix.txt"

echo "== fractions (S-mode $SMODE) $(date)"
if [ "$SMODE" = TRUE ]; then
  csx "$WORK/fractions" --mixture mixture.txt --sigmatrix sigmatrix.txt \
    --refsample refsample.txt --perm 0 --rmbatchSmode TRUE --absolute FALSE --QN FALSE --verbose TRUE
else
  csx "$WORK/fractions" --mixture mixture.txt --sigmatrix sigmatrix.txt \
    --perm 0 --rmbatchSmode FALSE --absolute FALSE --QN FALSE --verbose TRUE
fi

scripts/rscript.sh scripts/03_cibersortx_collect.R "$RUN"
echo "== done $(date)"
