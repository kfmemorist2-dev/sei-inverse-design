#!/usr/bin/env python3
"""Consolidate the Li3PO4 Li-vacancy NEB barrier (M3) into one auditable artifact (2026-11-28).

S5 candidate-set stage: once the GPU Li3PO4 strict-parent NEB has been parsed into the
migration-evidence table (phase1_migration_surface_table_20261127.csv, via
consolidate_migration_evidence_v1.py), this script extracts the Li3PO4 forward barrier
with provenance and writes results/phase1_li3po4_barrier_consolidation_20261128.json
(pattern follows phase1_li2s_barrier_consolidation_20261128.json).

Gates: exits 2 (LI3PO4_ROW_MISSING) when the migration table has no Li3PO4 forward-barrier
row yet -> driver should treat as not-ready (GPU NEB pending), not as failure.
Analysis of recorded raw outputs only; no literature substitution.
"""
import argparse, csv, hashlib, json, os
from datetime import datetime, timezone

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
RUN_PARAM_KEYS = ["supercell", "atoms", "charge_e", "NELECT", "ENCUT_eV", "kmesh",
                  "hop_distance_A", "EDIFF_eV", "climb_fmax_eV_A", "vacancy_site_in_perfect",
                  "final_vacancy_site_in_perfect", "moving_atom_after_removal",
                  "imposed_vacancy_fraction", "method", "images", "pbc"]


def sha256_file(path):
    h = hashlib.sha256()
    try:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError as e:
        return "ERR:%s" % e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mig-csv",
                    default=os.path.join(PROJ, "results/phase1_migration_evidence_20261127/"
                                               "phase1_migration_surface_table_20261127.csv"))
    ap.add_argument("--out", default=os.path.join(PROJ, "results/phase1_li3po4_barrier_consolidation_20261128.json"))
    a = ap.parse_args()
    with open(a.mig_csv) as f:
        rows = list(csv.DictReader(f))
    got = []
    for r in rows:
        if "li3po4" not in (r.get("job") or "").lower():
            continue
        fb = (r.get("forward_barrier_eV") or "").strip()
        if not fb:
            continue
        try:
            fbv = float(fb)
        except ValueError:
            continue
        got.append((fbv, r))
    if not got:
        print("LI3PO4_ROW_MISSING: no Li3PO4 forward-barrier row in migration table yet "
              "(GPU NEB pending); nothing consolidated.")
        raise SystemExit(2)
    got.sort(key=lambda x: x[0])
    barrier, row = got[0]
    job = row["job"]
    doc = {
        "phase": "Li3PO4",
        "barrier_forward_eV": barrier,
        "barrier_reverse_eV": float(row["reverse_barrier_eV"]) if (row.get("reverse_barrier_eV") or "").strip() else None,
        "force_converged": row.get("force_converged") == "True",
        "job": job,
        "migration_table_path": a.mig_csv,
        "migration_table_row": {k: v for k, v in row.items() if k not in ("job",)},
        "admission": "raw-recorded value; production admission pending elastic-conv/k-convergence audit (GPU)",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    rjp = os.path.join(PROJ, "queue", job, "result.json")
    if os.path.exists(rjp):
        try:
            d = json.load(open(rjp))
            doc["run_params"] = {k: d[k] for k in RUN_PARAM_KEYS if k in d}
            doc["provenance"] = {
                "result_json": rjp,
                "result_json_sha256": sha256_file(rjp),
                "host": d.get("host") or d.get("hostname") or "P40",
            }
            for k in ("saddle_energy_eV", "endpoint_energy_eV", "migration_barrier_eV",
                      "forward_barrier_eV", "reverse_barrier_eV", "climbing_image_converged"):
                if k in d:
                    doc[k] = d[k]
        except Exception as e:
            doc["provenance_error"] = ("ERR:%s" % e)
            doc["provenance"] = {"result_json": rjp, "result_json_sha256": sha256_file(rjp)}
    else:
        doc["provenance"] = {"note": "queue/<job>/result.json not found; values from migration-table row only"}
    with open(a.out, "w") as f:
        json.dump(doc, f, indent=1, sort_keys=True)
    print("LI3PO4_Ea_CONSOLIDATED job=%s forward=%.6f eV reverse=%s converged=%s" % (
        job, barrier, doc["barrier_reverse_eV"], doc["force_converged"]))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
