#!/bin/bash
# scripts/run_reproduction.sh
# =============================================================================
# PURPOSE
#   Run the reproduction arm (ARM=reproduction: Wu's 46 types, paper-style 15% reference
#   sampling, see config.R) in order, stopping at the first failure:
#     1. simulate          scripts/simulate_pseudobulk.R
#     2. nnls_pseudobulk   scripts/run_nnls.R pseudobulk
#     3. music_pseudobulk  scripts/run_music.R pseudobulk
#     4. nnls_metabric     scripts/run_nnls.R metabric
#     5. music_metabric    scripts/run_music.R metabric
#
# HOW TO RUN (from anywhere; it moves to the repo root; on a compute node, NOT the login node)
#   DEV=1 bash scripts/run_reproduction.sh   # dev mode (DEV_MODE=TRUE): small, fast test run
#   bash scripts/run_reproduction.sh         # full run (DEV_MODE=FALSE); normally via
#                                            #   sbatch scripts/run_reproduction.slurm
#   Conda env: $CONDA_ENV (default "decon_v2", Brennan's copy of environment.yml's "decon"),
#   activated unless it is already active.
#
# OUTPUTS
#   Results: ref/pseudobulk_reproduction[_dev]/ and results/reproduction/fractions/
#            (dev: ref/results_dev/reproduction/)
#   Logs:    logs/reproduction[_dev]/<step>.log  console output of each step
#            logs/reproduction[_dev]/<step>.time GNU time report (peak RAM, CPU time)
#            logs/reproduction[_dev]/status      RUNNING, then DONE or FAILED at <step>
# =============================================================================
set -Eeuo pipefail   # -E: the ERR trap also fires inside run(), so the status file says FAILED
cd "$(dirname "$0")/.."

export ARM=reproduction
if [ "${DEV:-0}" = "1" ]; then export DEV_MODE=TRUE; suffix=_dev; else export DEV_MODE=FALSE; suffix=""; fi

CONDA_ENV=${CONDA_ENV:-decon_v2}
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
  eval "$(conda shell.bash hook)"
  set +u; conda activate "$CONDA_ENV"; set -u   # activate scripts can reference unset variables
fi

log_dir="logs/reproduction${suffix}"
mkdir -p "$log_dir"
status="$log_dir/status"
step="start"
trap 'echo "FAILED at $step" > "$status"; echo "== FAILED at $step (see $log_dir/$step.log)"' ERR
echo RUNNING > "$status"
echo "== ARM=$ARM DEV_MODE=$DEV_MODE conda env: $CONDA_ENV ($(command -v Rscript)) $(date)"

run() {
  step=$1; shift
  local t0=$SECONDS
  echo "== $step $(date)"
  /usr/bin/time -v -o "$log_dir/$step.time" Rscript "$@" 2>&1 | tee "$log_dir/$step.log"
  printf "== %s done in %dm %02ds (peak RAM: %s kB)\n" "$step" $(((SECONDS - t0) / 60)) $(((SECONDS - t0) % 60)) \
    "$(awk -F': ' '/Maximum resident set size/ {print $2}' "$log_dir/$step.time")"
}

total0=$SECONDS
run simulate         scripts/simulate_pseudobulk.R
run nnls_pseudobulk  scripts/run_nnls.R pseudobulk
run music_pseudobulk scripts/run_music.R pseudobulk
run nnls_metabric    scripts/run_nnls.R metabric
run music_metabric   scripts/run_music.R metabric

echo DONE > "$status"
printf "== all steps done in %dm %02ds, %s\n" $(((SECONDS - total0) / 60)) $(((SECONDS - total0) % 60)) "$(date)"
