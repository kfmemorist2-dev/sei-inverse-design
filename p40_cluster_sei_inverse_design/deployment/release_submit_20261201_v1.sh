#!/bin/bash
# SEI Phase-1 GPU release driver (v1, 2026-11-28).
# Purpose: after 507_0/507_1 (sei_beta_escape_P40, gres gpu:1 each, 4-day limit) finish
# (~2026-12-01 06:35 UTC based on start Nov 27 06:35Z), submit the 7 staged GPU batches
# in the agreed order, recording job ids. All computation stays behind Slurm.
#
# Usage:  bash deployment/release_submit_20261201_v1.sh [--check-only]
#   --check-only : verify files + cluster state, print jobs that WOULD be submitted, exit 0.
# Idempotent-ish: appends to results/phase1_release_submit_20261201.jobids.txt; existing
# job names in the log are skipped on rerun so a crash mid-way + rerun does not duplicate.
set -euo pipefail
ROOT=<P40_SERVER_ROOT>/sei_inverse_design
DEP=$ROOT/deployment
LOG=$ROOT/results/phase1_release_submit_20261201.log
MARK=$ROOT/results/phase1_release_submit_20261201.jobids.txt
CHECK_ONLY=0
[ "${1:-}" = "--check-only" ] && CHECK_ONLY=1
mkdir -p "$ROOT/results"

echo "==== $(date -u) release_submit v1 CHECK_ONLY=$CHECK_ONLY ====" | tee -a "$LOG"

# --- preconditions -------------------------------------------------------
JOBS=(
  "li3po4_neb_2x1x1|Li3PO4_strict_parent_NEB_P40_v1_GPU_stages.sbatch"
  "li3po4_neb_2x2x1|Li3PO4_strict_parent_NEB_P40_v1_2x2x1_GPU_stages.sbatch"
  "elastic_audit_168|elastic_conv_audit_v1_20261128_GPU.sbatch"
  "fraction_screen_3m|fraction_screen_LiF_Li2O_P40_GPU.sbatch"
  "holdout_tier1_6f|holdout_dftlbl_gpu_20261128.sbatch"
  "strat_holdout_tier2_4f|strat_holdout_dftlbl_gpu_20261128.sbatch"
  "metal_bulk_ref|metal_bulk_elastic_ref_P40_v1_20261128_GPU.sbatch"
)
missing=0
for entry in "${JOBS[@]}"; do
  nam=${entry%%|*}; sb=${entry#*|}
  [ -f "$DEP/$sb" ] || { echo "MISSING $DEP/$sb" | tee -a "$LOG"; missing=1; }
done
[ "$missing" -eq 1 ] && { echo "ABORT: staged sbatch files missing" | tee -a "$LOG"; exit 3; }

# guard: block while 507 jobs are still consuming both GPUs
if squeue -u aiuser -h -o "%j" | grep -q "sei_beta_escape"; then
  echo "BLOCKED: sei_beta_escape still running at $(date -u); abort (no submissions)." | tee -a "$LOG"
  exit 2
fi

echo "--- cluster state ---" | tee -a "$LOG"
sinfo -o "%P %a %G %D %t %N" | tee -a "$LOG"
squeue -u aiuser -o "%.10i %.20j %.8T %.10M %R" | tee -a "$LOG"

touch "$MARK"
submit() {
  local nam=$1 sb=$2
  if grep -q "^$nam " "$MARK" 2>/dev/null; then
    echo "SKIP (already recorded): $nam" | tee -a "$LOG"
    return 0
  fi
  echo "SUBMIT $nam -> $DEP/$sb ($(date -u))" | tee -a "$LOG"
  if [ "$CHECK_ONLY" -eq 1 ]; then
    echo "  [check-only] would submit" | tee -a "$LOG"
    return 0
  fi
  local id
  id=$(sbatch --parsable "$DEP/$sb")
  echo "$nam $id" >> "$MARK"
  echo "  -> jobid $id" | tee -a "$LOG"
}

for entry in "${JOBS[@]}"; do
  submit "${entry%%|*}" "${entry#*|}"
done

if [ "$CHECK_ONLY" -eq 0 ]; then
  echo "ALL_SUBMITTED $(date -u)" | tee -a "$LOG"
  echo "--- final queue ---"
  squeue -u aiuser -o "%.10i %.20j %.8T %.10M %R"
fi
echo "MARK: $(cat "$MARK" 2>/dev/null | tr '\n' ' ')" | tee -a "$LOG"
echo "DONE release_submit v1" | tee -a "$LOG"