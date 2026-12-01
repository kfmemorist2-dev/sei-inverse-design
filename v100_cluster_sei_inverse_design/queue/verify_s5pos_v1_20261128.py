#!/usr/bin/env python3
"""S5 positive-path + migration-evidence snapshot (2026-11-28, goal continuation). SLURM ONLY.
1) Synthetic Li3PO4 M3 row appended to a TEMP copy of the migration table -> consolidate
   script must write phase1_li3po4_barrier_consolidation artifact with the row's barrier.
2) Raw dump of per-phase migration_barriers_eV from the current evidence matrix (provenance
   check: values come from recorded result.jsons, not literature).
Nothing under results/ is modified.
"""
import csv, json, os, subprocess

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
PY = PROJ + "/runtime/p40_CPU_portable_v1_20261105/bin/python3"
SRC = os.path.join(PROJ, "results/phase1_migration_evidence_20261127",
                   "phase1_migration_surface_table_20261127.csv")
EVM = os.path.join(PROJ, "results/phase1_evidence_matrix_20261128.json")

# --- 2) raw migration evidence snapshot (before synthetic test) ---
ev = json.load(open(EVM))
for r in ev["phases"]:
    print("MIG %s bars=%s note=%s" % (r["phase"], r.get("migration_barriers_eV"), r.get("migration_note")))

# --- 1) S5 positive path on a temp table copy ---
tmpd = "/tmp/s5_pos_20261128"
os.makedirs(tmpd, exist_ok=True)
rows = list(csv.DictReader(open(SRC)))
fieldnames = list(rows[0].keys())
srow = {"job": "Li3PO4_strict_parent_NEB_P40_v1_2x2x1_GPU_stages", "family": "M3",
        "forward_barrier_eV": "0.6123", "reverse_barrier_eV": "0.6119", "barrier_eV": "",
        "force_converged": "True", "admitted": "False", "encut_eV": "700",
        "endpoints": "CI_NEB_complete", "stage": "result_json",
        "archive": os.path.join(PROJ, "queue/Li3PO4_strict_parent_NEB_P40_v1_2x2x1_GPU_stages/result.json"),
        "verify": "parsed"}
rows.append(srow)
outcsv = os.path.join(tmpd, "mig_synth.csv")
with open(outcsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(rows)
outjson = os.path.join(tmpd, "li3po4_consol.json")
r = subprocess.run([PY, os.path.join(PROJ, "scripts/consolidate_li3po4_neb_ea_v1_20261128.py"),
                    "--mig-csv", outcsv, "--out", outjson], capture_output=True, text=True)
assert r.returncode == 0, (r.returncode, r.stdout, r.stderr)
doc = json.load(open(outjson))
assert doc["phase"] == "Li3PO4" and abs(doc["barrier_forward_eV"] - 0.6123) < 1e-9, doc
assert doc["force_converged"] is True and doc["barrier_reverse_eV"] == 0.6119
print("S5_POSITIVE_OK barrier_forward=%.6f reverse=%s converged=%s job=%s" % (
    doc["barrier_forward_eV"], doc["barrier_reverse_eV"], doc["force_converged"], doc["job"]))
print("artifact keys:", sorted(doc.keys()))
print("S5_POS_VERIFY_DONE")
