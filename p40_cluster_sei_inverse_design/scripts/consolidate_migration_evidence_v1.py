#!/usr/bin/env python3
"""Phase-1 Li-vacancy migration (M3) + contact/surface (M4) evidence consolidation (P40 CPU/Slurm).

Walks queue/* checkpoint zips/jsons and job result.jsons for NEB/frozen/escape/path (M3)
and surface/interface (M4) families, extracts barriers/energies and archive hashes,
emits a consolidated table + verification + gap notes. Analysis of raw outputs only.
"""
import csv, glob, hashlib, json, os, re

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"

def sha256_file(path):
    h = hashlib.sha256()
    try:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError as e:
        return f"ERR:{e}"

M3_PAT = re.compile(r"(neb|frozen_check|path_converg|escaped|refined_chain|basal|saddle|vertical|endpoint)", re.I)
M4_PAT = re.compile(r"(surface|interface|contact|metal)", re.I)

rows = []
seen = set()
qdir = os.path.join(PROJ, "queue")
for job_dir in sorted(os.listdir(qdir)):
    jp = os.path.join(qdir, job_dir)
    if not os.path.isdir(jp):
        continue
    is_m3 = bool(M3_PAT.search(job_dir))
    is_m4 = bool(M4_PAT.search(job_dir))
    if not (is_m3 or is_m4):
        continue
    rj = os.path.join(jp, "result.json")
    if os.path.exists(rj):
        try:
            d = json.load(open(rj))
            key = (job_dir, "result")
            if key not in seen:
                seen.add(key)
                row = dict(job=job_dir, family="M3" if is_m3 else "M4",
                           forward_barrier_eV=d.get("forward_barrier_eV"),
                           reverse_barrier_eV=d.get("reverse_barrier_eV"),
                           barrier_eV=d.get("barrier_eV", d.get("migration_barrier_eV")),
                           force_converged=d.get("force_converged", d.get("converged")),
                           admitted=str(d.get("production_transport_admitted", "")),
                           encut_eV=d.get("metadata", {}).get("ENCUT_eV") if isinstance(d.get("metadata"), dict) else None,
                           endpoints=d.get("energy_eV", ""),
                           stage="result_json", archive="", verify="parsed")
                rows.append(row)
        except Exception as e:
            rows.append(dict(job=job_dir, family="M3" if is_m3 else "M4", forward_barrier_eV="", reverse_barrier_eV="", barrier_eV=f"ERR:{e}", force_converged="", admitted="", encut_eV="", endpoints="", stage="parse_err", archive="", verify="PARSE_ERR"))
    # checkpoint ledger
    for cp in glob.glob(os.path.join(qdir, job_dir + "_checkpoint_*.json")):
        try:
            c = json.load(open(cp))
        except Exception:
            continue
        arch = c.get("archive", "")
        st = c.get("current_observed_state", {}) or {}
        key = (c.get("sha256", cp), "cp")
        if key in seen:
            continue
        seen.add(key)
        v = "N/A"
        if arch and os.path.exists(arch):
            s = sha256_file(arch)
            v = "OK" if s == c.get("sha256") else "MISMATCH"
        elif arch:
            v = "MISSING"
        rows.append(dict(job=c.get("job", job_dir), family="M3" if M3_PAT.search(c.get("job", job_dir) or "") else "M4",
                         forward_barrier_eV="", reverse_barrier_eV="", barrier_eV="",
                         force_converged="", admitted=str(st.get("production_transport_admitted", "")),
                         encut_eV="", endpoints=str(st.get("stage", "")), stage="checkpoint",
                         archive=arch, verify=v))

out = os.path.join(PROJ, "results", "phase1_migration_evidence_20261127")
os.makedirs(out, exist_ok=True)
csvp = os.path.join(out, "phase1_migration_surface_table_20261127.csv")
cols = ["job", "family", "forward_barrier_eV", "reverse_barrier_eV", "barrier_eV", "force_converged", "admitted", "encut_eV", "endpoints", "stage", "archive", "verify"]
with open(csvp, "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in cols})
verp = os.path.join(out, "phase1_migration_archive_verify_20261127.json")
with open(verp, "w") as fo:
    json.dump([r for r in rows if r.get("archive")], fo, indent=1)

# gaps: per-phase barrier availability
phases = ["LiF", "Li2O", "Li2S", "Li3N", "Li3PO4", "Li2CO3", "AgF", "Ag2S"]
gap = ["# Phase-1 Li-vacancy migration / contact evidence (2026-11-27, P40 CPU/Slurm)", "",
       "Per-phase migration barrier availability (from parsed result.jsons; values are raw-recorded, production not admitted):", ""]
for ph in phases:
    has = [r for r in rows if ph.lower() in r["job"].lower() and r["forward_barrier_eV"]]
    if has:
        for r in has:
            gap.append(f"- {ph}: forward={r['forward_barrier_eV']} eV reverse={r['reverse_barrier_eV']} eV converged={r['force_converged']} job={r['job']}")
    else:
        gap.append(f"- {ph}: NO recorded migration barrier.")
gap += ["", "Notes:",
        "- Tables derive from raw result.json/checkpoint ledgers only; no new DFT.",
        "- Li2CO3 unavailable (no C PAW). Li3PO4/AgF/Ag2S barrier evidence absent so far.",
        "- M4 includes Li/Ag surface references, surface-energy pilot, and interface-validation batches; contact *stability* production admission pending k/vacuum audits."]
gapp = os.path.join(out, "phase1_migration_gaps_20261127.md")
with open(gapp, "w") as fo:
    fo.write("\n".join(gap))

print("=== PHASE1 MIGRATION/SURFACE EVIDENCE CONSOLIDATION ===")
print(f"rows: {len(rows)}")
m3 = [r for r in rows if r["family"] == "M3"]
m4 = [r for r in rows if r["family"] == "M4"]
print(f"M3 rows: {len(m3)}; M4 rows: {len(m4)}")
for r in sorted(rows, key=lambda x: (x["family"], x["job"])):
    if r["stage"] == "result_json":
        print(f"  [{r['family']}] {r['job']}: fwd={r['forward_barrier_eV']} rev={r['reverse_barrier_eV']} conv={r['force_converged']}")
print("outputs:", csvp, verp, gapp, sep="\n  ")
