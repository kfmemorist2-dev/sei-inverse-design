#!/bin/bash
# SEI Phase-1 production candidate-set regeneration driver (skeleton, v1, 2026-11-28).
# Purpose: after the 2026-12-01 GPU release (release_submit_20261201_v1.sh) finishes, regenerate
# the production candidate set in one auditable, re-runnable pass:
#   S1 elastic convergence audit analysis (7 phases, mesh 7^3/9^3, 168+ statics)
#   S2 production band gaps        (extract_band_gap_production_v2 --layout audit)
#   S3 production caveats          (generate_band_gap_caveats_production v1)
#   S4 metal bulk elastic          (Li/Ag refs; metal-audit OUTCARs -> elastic C via analyze_cubic_elastic_v1_20261128)
#   S5 Li3PO4 NEB Ea consolidation (gate: barrier recorded in migration table -> phase1_li3po4_barrier_consolidation)
#   S6 evidence matrix regeneration (compute_phase1_evidence_matrix_v1)
#   S7 production screening        (--gaps S2 --caveats S3, method-B + caveats gating)
#   S9 multi-objective candidate set (assemble_multiobjective_candidateset v1)
#   S8 archive + hash log
# All computation stays behind Slurm; this driver only launches/verifies/reports.
# Usage: bash deployment/regen_production_candidateset_v1_20261128.sh [--check-only]
# Markers: results/regen_production_candidateset_20261128.{log,markers}
# Idempotent: a stage is skipped if its marker exists (marker file in $MARK).
set -euo pipefail
ROOT=<P40_SERVER_ROOT>/sei_inverse_design
DEP=$ROOT/deployment
RES=$ROOT/results
LOG=$RES/regen_production_candidateset_20261128.log
MARK=$RES/regen_production_candidateset_20261128.markers
PY=$ROOT/runtime/p40_CPU_portable_v1_20261105/bin/python3
CHECK_ONLY=0
[ "${1:-}" = "--check-only" ] && CHECK_ONLY=1
mkdir -p "$RES"
echo "==== $(date -u) regen_production_candidateset v1 CHECK_ONLY=$CHECK_ONLY ====" | tee -a "$LOG"

say() { echo "$*" | tee -a "$LOG"; }
mark() { echo "$1" >> "$MARK"; }
have_marker() { grep -qx "$1" "$MARK" 2>/dev/null || return 1; }

AUDIT_DIR=$DEP/elastic_conv_audit_v1_20261128
METAL_ROOT=$DEP/metal_bulk_elastic_ref_v1_20261128
MIG_CSV=$RES/phase1_migration_evidence_20261127/phase1_migration_surface_table_20261127.csv

# ---------- S0 preconditions ----------
say "S0 preconditions (GPU release completion + inputs):"
audit_outcars=$(find "$AUDIT_DIR" -mindepth 3 -maxdepth 3 -name OUTCAR 2>/dev/null | wc -l) || audit_outcars=0
say "  elastic-audit OUTCARs present: $audit_outcars (need >= 168)"
li3po4_row=$(grep -c "Li3PO4" "$MIG_CSV" 2>/dev/null || true)
say "  Li3PO4 rows in migration table: ${li3po4_row:-0} (need >= 1)"
running=$(squeue -u aiuser -h 2>/dev/null | wc -l) || running=0
say "  running aiuser/p40 jobs: $running (need 0)"
metal_li=$(find "$METAL_ROOT/Li/audit" -name OUTCAR 2>/dev/null | wc -l) || metal_li=0
metal_ag=$(find "$METAL_ROOT/Ag/audit" -name OUTCAR 2>/dev/null | wc -l) || metal_ag=0
say "  metal audit OUTCARs: Li=$metal_li Ag=$metal_ag"

# ---------- stage readiness ----------
check_stage () {
  local name=$1; shift
  local marker=$1; shift
  local desc="$*"
  if have_marker "$name"; then
    say "  [$name] done (marker present)"
    return 0
  fi
  if [ -n "$marker" ] && [ "$marker" != "HOOK" ] && [ ! -e "$marker" ]; then
    say "  [$name] MISSING $marker -> $desc"
    return 1
  fi
  say "  [$name] ready -> $desc"
  return 0
}

say "S1-S8 stage readiness:"
check_stage S1 "$RES/phase1_elastic_conv_audit_20261128/elastic_conv_audit_0.01.json" \
  "analyze_elastic_conv_audit_v1 (GPU elastic audit 168+ statics, mesh 7^3/9^3)" || true
check_stage S2 "$RES/phase1_band_gap_production_v2_20261128.json" \
  "extract_band_gap_production_v2 --layout audit" || true
check_stage S3 "$RES/phase1_band_gap_caveats_production_20261128.json" \
  "generate_band_gap_caveats_production_v1 (needs S2)" || true
check_stage S4 "$RES/metal_bulk_elastic_ref_20261128/metal_Li_elastic_20261128.json" \
  "analyze_cubic_elastic_v1_20261128 (metal audit OUTCARs -> Li/Ag elastic C json)" || true
check_stage S5 "$RES/phase1_li3po4_barrier_consolidation_20261128.json" \
  "consolidate_li3po4_neb_ea_v1 (needs Li3PO4 migration-table row)" || true
check_stage S6 "$RES/phase1_evidence_matrix_20261128.json" \
  "compute_phase1_evidence_matrix_v1 (needs S1,S4,S5)" || true
check_stage S7 "$RES/phase1_multiobjective_screening_production_20261128.json" \
  "compute_phase1_multiobjective_screening_v1 --gaps S2 --caveats S3" || true

if [ "$CHECK_ONLY" -eq 1 ]; then
  say "CHECK-ONLY: no compute performed."
  exit 0
fi

# ---------- execute ----------
if [ "${audit_outcars:-0}" -lt 168 ] || [ "${running:-0}" -ne 0 ]; then
  say "ABORT: GPU release not complete (audit_outcars=${audit_outcars:-0} running=${running:-0})."
  exit 3
fi
if ! have_marker S4; then
  if [ "${metal_li:-0}" -lt 1 ] || [ "${metal_ag:-0}" -lt 1 ]; then
    say "ABORT: S4 metal audit data absent (Li=${metal_li:-0} Ag=${metal_ag:-0} OUTCARs). GPU metal_bulk_ref not complete."
    exit 3
  fi
fi

run_stage () {
  local name=$1; shift
  if have_marker "$name"; then say "skip $name (already done)"; return 0; fi
  say "RUN $name: $*"
  "$@" | tee -a "$LOG"
  mark "$name"
}

run_stage S1 "$PY" "$ROOT/scripts/analyze_elastic_conv_audit_v1_20261128.py" \
  --deployment "$AUDIT_DIR" \
  --out "$RES/phase1_elastic_conv_audit_20261128" \
  --pilot-json "$RES/phase1_elastic_corrected_20261128/elastic_corrected_20261128.json" \
  --magnitude 0.01

run_stage S2 "$PY" "$ROOT/scripts/extract_band_gap_production_v2_20261128.py" \
  --layout audit --out "$RES/phase1_band_gap_production_v2_20261128"

run_stage S3 "$PY" "$ROOT/scripts/generate_band_gap_caveats_production_v1_20261128.py" \
  --in "$RES/phase1_band_gap_production_v2_20261128.json" \
  --out "$RES/phase1_band_gap_caveats_production_20261128"

if ! have_marker S4; then
  say "RUN S4: analyze_cubic_elastic (Li, Ag) from metal audit OUTCARs"
  "$PY" "$ROOT/scripts/analyze_cubic_elastic_v1_20261128.py" --metal Li --root "$METAL_ROOT" --out "$RES/metal_bulk_elastic_ref_20261128" | tee -a "$LOG"
  "$PY" "$ROOT/scripts/analyze_cubic_elastic_v1_20261128.py" --metal Ag --root "$METAL_ROOT" --out "$RES/metal_bulk_elastic_ref_20261128" | tee -a "$LOG"
  mark S4
fi

if ! have_marker S5; then
  say "RUN S5: Li3PO4 NEB Ea consolidation"
  li3po4_rowc=$(grep -ci "Li3PO4" "$MIG_CSV" 2>/dev/null || true)
  if [ "${li3po4_rowc:-0}" -lt 1 ] && [ ! -f "$RES/phase1_li3po4_barrier_consolidation_20261128.json" ]; then
    say "  Li3PO4 missing from migration table; re-running consolidate_migration_evidence_v1"
    "$PY" "$ROOT/scripts/consolidate_migration_evidence_v1.py" | tee -a "$LOG" || true
  fi
  if "$PY" "$ROOT/scripts/consolidate_li3po4_neb_ea_v1_20261128.py" | tee -a "$LOG"; then
    mark S5
  else
    say "S5 not ready: Li3PO4 barrier not consolidated yet (GPU NEB pending); retry on next regen pass."
    exit 3
  fi
fi

run_stage S6 "$PY" "$ROOT/scripts/compute_phase1_evidence_matrix_v1_20261128.py" \
  --metal-dir "$RES/metal_bulk_elastic_ref_20261128"

run_stage S7 "$PY" "$ROOT/scripts/compute_phase1_multiobjective_screening_v1_20261128.py" \
  --gaps "$RES/phase1_band_gap_production_v2_20261128.json" \
  --caveats "$RES/phase1_band_gap_caveats_production_20261128.json" \
  --out "$RES/phase1_multiobjective_screening_production_20261128"

run_stage S9 "$PY" "$ROOT/scripts/assemble_multiobjective_candidateset_v1_20261128.py" \
  --screening "$RES/phase1_multiobjective_screening_production_20261128.json" \
  --out "$RES/phase1_multiobjective_candidateset_20261128"

say "S8 archive + hashes:"
cd "$RES"
for f in phase1_elastic_conv_audit_20261128 phase1_band_gap_production_v2_20261128.json \
         phase1_band_gap_caveats_production_20261128.json \
         phase1_li3po4_barrier_consolidation_20261128.json \
         metal_bulk_elastic_ref_20261128 phase1_multiobjective_screening_production_20261128.json \
         phase1_multiobjective_candidateset_20261128.json phase1_evidence_matrix_20261128.json; do
  [ -e "$f" ] && { sha256sum "$f" | tee -a "$LOG"; }
done
say "==== regen driver finished $(date -u) ===="