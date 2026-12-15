#!/bin/bash
# =============================================================================
# run_full_plan.sh
# Full simulation plan of the synthetic AR(1) design (Tables 4-6 and S1-S11).
#
# AR(1) design, m = 5000 SNPs in blocks of 50, 15 causal SNPs, B = 50
# replicates per cell, rho in {0.8, 0.95, 0.98}, gamma in {0.2, 0.6, 0.9},
# n in {80, 1000}, four prior scenarios (informative, uniform, misspecified,
# mixed).
#   Fixed K = 15   : tau in {0.2, 0.5, 1}, six in-house scores + SuSiE with
#                    the prior weights (L = 20 effects)
#   Stopping rules : tau = 0.2, six in-house scores, adjusted R^2, BIC, eBIC
#                    and posterior thresholds derived from one path of at
#                    most 30 steps
# Per-replicate seeds depend on (seed, b, n, rho, gamma, tau) only, so every
# cell is reproducible on its own and the data sets are paired across the
# four scenarios.
#
# Output: $PLAN/results/results_full_{fixed,adaptive}_n{80,1000}_{scenario}.rds
# (16 files), read by make_full_plan_tables.R --plan_dir $PLAN.
#
# Usage (from code/):  bash run_full_plan.sh [N_CORES] [PLAN_DIR]
#   defaults: N_CORES = number of cores - 2, PLAN_DIR = ../full_plan
# Idempotent: a job whose output exists is skipped. Main log: $PLAN/logs/run_full_plan.log
# Indicative cost with 28 workers: about 1 h per fixed n = 80 file, 3.5 h per
# fixed n = 1000 file, 3 h per adaptive n = 80 file and 2-3 h per adaptive
# n = 1000 file.
# =============================================================================
set -u
cd "$(dirname "$0")"
NC=${1:-$(( $(getconf _NPROCESSORS_ONLN) - 2 ))}
PLAN=${2:-../full_plan}
mkdir -p "$PLAN/results" "$PLAN/logs" "$PLAN/ar1_cache"
PLAN=$(cd "$PLAN" && pwd)
LOG="$PLAN/logs/run_full_plan.log"
ts() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

# One BLAS thread per R process (the script parallelises over replicates).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export AR1_FACTOR_DIR="$PLAN/ar1_cache"

COMMON="--design synthetic --m_synth 5000 --block_size 50 --n_causal 15 --K_fixed 15 \
--placement A --rho_grid 0.8,0.95,0.98 --gamma_grid 0.2,0.6,0.9 --S_mc 100 --B 50 \
--seed 2026 --multiple_exact TRUE --skip_lasso TRUE"

# run_job MODE N SCENARIO
run_job() {
  local mode=$1 n=$2 scn=$3
  local out="$PLAN/results/results_full_${mode}_n${n}_${scn}.rds"
  local name; name=$(basename "$out" .rds)
  if [ -s "$out" ]; then ts "SKIP $name (exists)"; return 0; fi
  local extra
  if [ "$mode" = fixed ]; then
    extra="--K_mode fixed --tau_grid 0.2,0.5,1 --susie_L 20 --skip_susie_unif TRUE"
  else
    extra="--K_mode adaptive --tau_grid 0.2 --skip_susie TRUE"
  fi
  ts ">>> $name"
  Rscript Benchmark_External.R $COMMON $extra --n_grid "$n" \
      --scenario "$scn" --n_cores "$NC" --outfile "$out" > "$PLAN/logs/$name.log" 2>&1 \
    || { ts "FAIL $name ($PLAN/logs/$name.log)"; return 1; }
  [ -s "$out" ] || { ts "FAIL $name (no output, $PLAN/logs/$name.log)"; return 1; }
  ts "done $name"
}

ts "=== start (cores: $NC, plan: $PLAN) ==="
for mode in fixed adaptive; do
  for n in 80 1000; do
    for scn in informative uniform misspecified mixed; do
      run_job "$mode" "$n" "$scn"
    done
  done
done
ts "=== FULL_PLAN_DONE ==="
