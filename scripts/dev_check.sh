#!/bin/bash
# scripts/dev_check.sh
# =============================================================================
# PURPOSE
#   Dev-mode end-to-end check, in order, stopping at the first failure:
#     1. labels    load_sc(cfg) gives 46 cell types
#     2. simulate  scripts/simulate_pseudobulk.R
#     3. nnls      scripts/run_nnls.R pseudobulk
#     4. music     scripts/run_music.R pseudobulk (peak memory measured with GNU time)
#
# HOW TO RUN (repo root, on a compute node, decon env active; NOT the login node)
#   bash scripts/dev_check.sh                      # comparison arm (default)
#   ARM=reproduction bash scripts/dev_check.sh     # reproduction arm
#
# OUTPUTS (logs/, git-ignored)
#   dev_<arm>_<step>.log   console output of each step
#   dev_<arm>_music.time   GNU time report for MuSiC ("Maximum resident set size" = peak RAM)
#   dev_<arm>_status       RUNNING, then DONE or FAILED at <step>
#   Results themselves: ref/pseudobulk_<arm>_dev/ and ref/results_dev/<arm>/
# =============================================================================
set -Eeuo pipefail   # -E: the ERR trap also fires inside run(), so the status file says FAILED
export DEV_MODE=TRUE ARM=${ARM:-comparison}
cd "$(dirname "$0")/.."
mkdir -p logs
status="logs/dev_${ARM}_status"
step="start"
trap 'echo "FAILED at $step" > "$status"; echo "== FAILED at $step (see logs/dev_${ARM}_${step}.log)"' ERR
echo RUNNING > "$status"

run() { step=$1; shift; echo "== $step $(date)"; "$@" 2>&1 | tee "logs/dev_${ARM}_${step}.log"; }

run labels   Rscript -e 'source(here::here("scripts", "config.R")); source(here::here("scripts", "deconv_utils.R"));
                         x <- load_sc(cfg); print(length(x$cell_types)); print(x$cell_types);
                         stopifnot("expected 46 cell types" = length(x$cell_types) == 46)'
run simulate Rscript scripts/simulate_pseudobulk.R
run nnls     Rscript scripts/run_nnls.R pseudobulk
run music    /usr/bin/time -v -o "logs/dev_${ARM}_music.time" Rscript scripts/run_music.R pseudobulk
grep "Maximum resident set size" "logs/dev_${ARM}_music.time"

echo DONE > "$status"
echo "== all steps done $(date)"
