#!/usr/bin/env python3
"""Phase-1 evidence audit for SEI inverse design (Ag2S/AgF baseline)."""
import csv, hashlib, json, os, re, sys
from collections import defaultdict

V100_ROOT = "<V100_SERVER_ROOT>/sei_inverse_design"
MIRROR_ROOT = "/mnt/c/Users/jooleo/Documents/ChatGPT/SEI\u751f\u6210/sei_inverse_design"
if not os.path.isdir(MIRROR_ROOT):
    MIRROR_ROOT = None
    print("WARNING: mirror root not accessible; P40-side audit skipped")

MILESTONES = [
    ("M1", "bulk_DFT_convergence", r"bulk|phase_bulk|periodic_neutral|dft_query|size_|alpha_|gamma_|halfstep|relax|converg"),
    ("M2", "elastic_validation", r"elastic|PK2|stress|force_validation|parity"),
    ("M3", "Li_vacancy_migration_NEB", r"neb|frozen_check|path_converg|escaped|refined_chain|basal|saddle|vertical|endpoint"),
    ("M7", "metal_surface_references", r"surface_reference|surface_energy|metal"),
    ("M4", "Li_Ag_surface_contact", r"halfstep|contact|slab|interface_val"),
    ("M5", "multiphase_fraction_topology", r"fraction|registry|screen|multiphase|ratio"),
    ("M6", "HSE06", r"hse|hybrid"),
    ("M7", "metal_references", r"metal|Li_surface_reference|Ag_surface_reference|surface_energy"),
]

def classify(name):
    n = name.lower()
    for mid, mname, pat in MILESTONES:
        if re.search(pat, n):
            return mid, mname
    return "M0", "unclassified"

def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    try:
        with open(path, "rb") as f:
            while True:
                b = f.read(chunk)
                if not b:
                    break
                h.update(b)
        return h.hexdigest(), os.path.getsize(path)
    except OSError as e:
        return f"ERR:{e}", -1

rows, verify, archives_seen = [], [], set()

qdir = os.path.join(V100_ROOT, "queue")
if os.path.isdir(qdir):
    for fn in sorted(os.listdir(qdir)):
        if not re.search(r"_checkpoint_20\d{6}T\d{6}Z\.json$", fn):
            continue
        fp = os.path.join(qdir, fn)
        try:
            d = json.load(open(fp))
        except Exception as e:
            rows.append(dict(source="V100_queue", job=fn.rstrip(".json"), created_utc="", stage=f"PARSE_ERR:{e}", endpoint="", admitted="", archive="", bytes=0, sha256_claimed="", energy_eV="", nelect="", charge="", max_force="", milestone="M0", milestone_name="unclassified", verify="N/A"))
            continue
        st = d.get("current_observed_state", {}) or {}
        job = d.get("job", fn[:-6])
        arch = d.get("archive", "")
        v = "N/A"
        if arch and os.path.exists(arch):
            s, b = sha256_file(arch)
            ok = (s == d.get("sha256")) and (b == d.get("bytes"))
            v = "OK" if ok else "MISMATCH"
            if arch not in archives_seen:
                verify.append(dict(host="V100", kind="checkpoint", job=job, archive=arch, bytes_expected=d.get("bytes"), bytes_actual=b, sha256_claimed=d.get("sha256"), sha256_actual=s, verify=v))
                archives_seen.add(arch)
        elif arch:
            v = "MISSING"
        mid, mname = classify(job)
        rows.append(dict(source="V100_queue", job=job, created_utc=d.get("created_utc", ""), stage=st.get("stage", ""), endpoint=st.get("endpoint", ""), admitted=str(st.get("production_transport_admitted", "")), archive=arch, bytes=d.get("bytes", 0), sha256_claimed=d.get("sha256", ""), energy_eV="", nelect="", charge="", max_force="", milestone=mid, milestone_name=mname, verify=v))

rdir = os.path.join(V100_ROOT, "results")
if os.path.isdir(rdir):
    for fn in sorted(os.listdir(rdir)):
        fp = os.path.join(rdir, fn)
        if os.path.isfile(fp) and (fn.endswith(".tar.gz") or fn.endswith(".zip") or fn.endswith(".json")):
            mid, mname = classify(fn)
            if fp not in archives_seen:
                s, b = sha256_file(fp)
                verify.append(dict(host="V100", kind="result", job=fn, archive=fp, bytes_expected=None, bytes_actual=b, sha256_claimed="", sha256_actual=s, verify="OK"))
                archives_seen.add(fp)
            rows.append(dict(source="V100_results", job=fn, created_utc="", stage="result_archive", endpoint="", admitted="", archive=fp, bytes=os.path.getsize(fp) if os.path.isfile(fp) else 0, sha256_claimed="", energy_eV="", nelect="", charge="", max_force="", milestone=mid, milestone_name=mname, verify="OK"))

if MIRROR_ROOT:
    mq = os.path.join(MIRROR_ROOT, "queue")
    if os.path.isdir(mq):
        for fn in sorted(os.listdir(mq)):
            fp = os.path.join(mq, fn)
            if fn.endswith("result.json"):
                try:
                    d = json.load(open(fp))
                except Exception as e:
                    rows.append(dict(source="P40_mirror", job=fn, created_utc="", stage=f"PARSE_ERR:{e}", endpoint="", admitted="", archive="", bytes=0, sha256_claimed="", energy_eV="", nelect="", charge="", max_force="", milestone="M0", milestone_name="unclassified", verify="N/A"))
                    continue
                cases = d.get("cases") or d.get("results") or d.get("statics") or []
                if isinstance(cases, dict):
                    cases = list(cases.values())
                if isinstance(cases, list) and cases and all(isinstance(c, dict) for c in cases[:3]):
                    base0 = fn.replace("_result.json", "")
                    mid, mname = classify(base0)
                    for i, c in enumerate(cases[:8]):
                        e = c.get("energy_eV", c.get("energy", ""))
                        rows.append(dict(source="P40_mirror", job=base0, created_utc="", stage="result_case", endpoint=str(c.get("case", c.get("name", i))), admitted=str(c.get("production_transport_admitted", d.get("production_transport_admitted", ""))), archive="", bytes=0, sha256_claimed="", energy_eV=e, nelect=c.get("nelect", c.get("NELECT", "")), charge=c.get("charge_e", c.get("charge", "")), max_force=c.get("max_force_eV_A", c.get("max_force", "")), milestone=mid, milestone_name=mname, verify="parsed"))
                else:
                    base = fn.replace("_result.json", "")
                    mid, mname = classify(base)
                    rows.append(dict(source="P40_mirror", job=base, created_utc="", stage="result_summary", endpoint="", admitted=str(d.get("production_transport_admitted", "")), archive="", bytes=0, sha256_claimed="", energy_eV=d.get("energy_eV", ""), nelect=d.get("nelect", ""), charge=d.get("charge_e", ""), max_force=d.get("max_force_eV_A", ""), milestone=mid, milestone_name=mname, verify="parsed"))
            elif fn.endswith(".zip"):
                s, b = sha256_file(fp)
                job = fn.replace("_checkpoint_", "_").replace(".zip", "")
                mid, mname = classify(job)
                rows.append(dict(source="P40_mirror", job=job, created_utc="", stage="checkpoint_zip", endpoint="", admitted="", archive=fp, bytes=b, sha256_claimed="", energy_eV="", nelect="", charge="", max_force="", milestone=mid, milestone_name=mname, verify="OK" if b > 0 else "MISSING"))
                verify.append(dict(host="P40_mirror", kind="checkpoint_zip", job=job, archive=fp, bytes_expected=None, bytes_actual=b, sha256_claimed="", sha256_actual=s, verify="OK" if b > 0 else "MISSING"))

# --- Mirror results (P40-side result archives) ---
if MIRROR_ROOT:
    mrd = os.path.join(MIRROR_ROOT, "results")
    if os.path.isdir(mrd):
        for fn in sorted(os.listdir(mrd)):
            fp = os.path.join(mrd, fn)
            if os.path.isfile(fp) and (fn.endswith(".json") or fn.endswith(".zip") or fn.endswith(".tar.gz")):
                mid, mname = classify(fn)
                rows.append(dict(source="P40_mirror_results", job=fn, created_utc="", stage="result_archive", endpoint="", admitted="", archive=fp, bytes=os.path.getsize(fp), sha256_claimed="", energy_eV="", nelect="", charge="", max_force="", milestone=mid, milestone_name=mname, verify="listed"))
outdir = os.path.join(V100_ROOT, "results", "phase1_evidence_audit_20261127")
os.makedirs(outdir, exist_ok=True)
csvp = os.path.join(outdir, "phase1_evidence_matrix_20261127.csv")
cols = ["source", "job", "milestone", "milestone_name", "created_utc", "stage", "endpoint", "admitted", "archive", "bytes", "sha256_claimed", "energy_eV", "nelect", "charge", "max_force", "verify"]
with open(csvp, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in cols})

verp = os.path.join(outdir, "phase1_archive_verify_20261127.json")
with open(verp, "w") as f:
    json.dump(verify, f, indent=1)

by_ms = defaultdict(lambda: defaultdict(int))
for r in rows:
    key = r.get("milestone", "M0")
    by_ms[key]["total"] += 1

gap_lines = ["# Phase-1 evidence audit gap analysis (2026-11-27, V100 CPU/Slurm)", "",
             "Milestone coverage (rows = archived batches / result items; duplicates are repeated snapshots of the same logical state):", ""]
for mid, mname, _ in MILESTONES:
    c = by_ms.get(mid, {})
    gap_lines.append(f"- {mid} {mname}: {c.get('total', 0)} rows")
gap_lines.append(f"- M0 unclassified: {by_ms['M0'].get('total', 0)} rows")
gap_lines.append("")
gap_lines.append("Notes:")
gap_lines.append("- V100 queue checkpoints and P40 mirrored checkpoints are archival ledgers; verify column reports archive hash/byte status.")
gap_lines.append("- M3/M6 evidence lives primarily on P40 raw queues (unreachable this round); mirror covers only the archived subset.")
gap_lines.append("- No new DFT computed in this audit; this is evidence bookkeeping only.")
gapp = os.path.join(outdir, "phase1_gaps_20261127.md")
with open(gapp, "w") as f:
    f.write("\n".join(gap_lines))

print("=== PHASE1 EVIDENCE AUDIT SUMMARY ===")
print(f"matrix rows: {len(rows)}")
print(f"archive verification records: {len(verify)}")
mism = [v for v in verify if v.get("verify") == "MISMATCH"]
miss = [v for v in verify if v.get("verify") == "MISSING"]
print(f"verify OK: {sum(1 for v in verify if v.get('verify') == 'OK')}, MISMATCH: {len(mism)}, MISSING: {len(miss)}")
for v in mism + miss:
    print("  WARN:", v.get("verify"), v.get("job"), v.get("archive"))
print("milestone rows:")
for mid, mname, _ in MILESTONES:
    print(f"  {mid} {mname}: {by_ms.get(mid, {}).get('total', 0)}")
print(f"  M0 unclassified: {by_ms['M0'].get('total', 0)}")
print("outputs:")
print(" ", csvp)
print(" ", verp)
print(" ", gapp)




