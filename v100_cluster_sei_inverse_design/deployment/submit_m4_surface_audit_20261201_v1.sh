#!/bin/bash
# SEI Phase-1 M4: metal-surface k/vacuum/thickness convergence-audit submit driver (v1, 2026-11-28).
# Purpose: submit the M4 surface-energy convergence-audit statics after the 2026-12-01 GPU
# release cascade (release_submit_20261201_v1.sh) has fully drained, so the audit runs last
# and does not contend with the 7 release batches. Inputs pre-staged CPU-side by
# prepare_metal_surface_conv_audit_v1_20261128.py (deployment/phase1_metal_surface_conv_audit_20261128).
#
# Usage: bash deployment/submit_m4_surface_audit_20261201_v1.sh [--check-only]
# Guard: requires zero aiuser jobs in queue; exit 2 while any remain (mirrors release driver).
# Idempotent: results/phase1_m4_surface_audit_submit_20261201.jobids.txt (skip if recorded).
set -euo pipefail
ROOT=<P40_SERVER_ROOT>/sei_inverse_design
DEP=$ROOT/deployment
LOG=$ROOT/results/phase1_m4_surface_audit_submit_20261201.log
MARK=$ROOT/results/phase1_m4_surface_audit_submit_20261201.jobids.txt
SB=$DEP/metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch
CHECK_ONLY=0
[ "${1:-}" = "--check-only" ] && CHECK_ONLY=1
mkdir -p "$ROOT/results"
echo "==== $(date -u) submit_m4_surface_audit v1 CHECK_ONLY=$CHECK_ONLY ====" | tee -a "$LOG"

[ -f "$SB" ] || { echo "ABORT: missing $SB" | tee -a "$LOG"; exit 3; }
[ -f "$DEP/phase1_metal_surface_conv_audit_20261128/manifest.json" ] || {
  echo "ABORT: prep manifest missing; run prepare_metal_surface_conv_audit_v1_20261128.py first" | tee -a "$LOG"; exit 3; }

running=$(squeue -u aiuser -h -o "%i" 2>/dev/null | grep -v "^$" | wc -l) || running=0
echo "aiuser jobs in queue: $running (need 0)" | tee -a "$LOG"
if [ "$running" -ne 0 ]; then
  echo "WAIT: release cascade still active at $(date -u); abort (no submissions)." | tee -a "$LOG"
  exit 2
fi

echo "--- cluster state ---" | tee -a "$LOG"
squeue -u aiuser -o "%.10i %.20j %.8T %.10M %R" | tee -a "$LOG"
touch "$MARK"
if grep -q "^m4_surface_audit " "$MARK" 2>/dev/null; then
  echo "SKIP (already recorded): m4_surface_audit" | tee -a "$LOG"
else
  echo "SUBMIT m4_surface_audit -> $SB ($(date -u))" | tee -a "$LOG"
  if [ "$CHECK_ONLY" -eq 1 ]; then
    echo "  [check-only] would submit" | tee -a "$LOG"
  else
    id=$(sbatch --parsable "$SB")
    echo "m4_surface_audit $id" >> "$MARK"
    echo "  -> jobid $id" | tee -a "$LOG"
    squeue -u aiuser -o "%.10i %.20j %.8T %.10M %R" | tee -a "$LOG"
  fi
fi
echo "MARK: $(cat "$MARK" 2>/dev/null | tr '\n' ' ')" | tee -a "$LOG"
echo "DONE submit_m4_surface_audit v1" | tee -a "$LOG"