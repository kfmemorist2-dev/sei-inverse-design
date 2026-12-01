#!/bin/bash
set -euo pipefail
cd <MAIN_SERVER_ROOT>/sei_inverse_design
handoff=deployment/gamma_GPU_handoff_20261123
queue=deployment/sei_continuous_GPU_20261116
(
    flock -x 9
    if cmp -s "$queue/tasks.json" "$handoff/drained_tasks.json"; then
        next="$queue/tasks.gamma.${SLURM_JOB_ID}.tmp"
        cp "$handoff/full_tasks.json" "$next"
        mv "$next" "$queue/tasks.json"
    elif ! cmp -s "$queue/tasks.json" "$handoff/full_tasks.json"; then
        echo "Queue changed externally; preserving the current manifest" >&2
    fi
) 9>"$handoff/restore.lock"
exec bash "$queue/run_backfill_20261119.sbatch"
