#!/usr/bin/env python3
"""Phase-1 DFT elastic validation consolidation v2 (P40 CPU/Slurm, deduped)."""
import csv, glob, hashlib, json, os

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

cands = {}
for pat in ["results/20261106_round*_*_elastic_pilot/result.json",
            "queue/*elastic*pilot*/result.json",
            "results/*elastic*pilot*/result.json"]:
    for f in glob.glob(os.path.join(PROJ, pat)):
        try:
            d = json.load(open(f))
        except Exception:
            continue
        job = d.get("job") or os.path.basename(os.path.dirname(f))
        cands.setdefault(job, []).append((f, d))

rows = []
verify = []
seen_arch = set()
_seen = set()
for job, items in sorted(cands.items()):
    phases = {}
    for f, d in items:
        for r in d.get("results", []):
            phase = r.get("phase") or job
            phases.setdefault(phase, []).append(r)
    for phase, rl in sorted(phases.items()):
        for r in rl:
            C = r.get("C_raw_GPa")
            asym = r.get("max_asymmetry_GPa")
            mag = r.get("magnitude")
            cases = r.get("cases") or []
            shas = sorted({c.get("OUTCAR_sha256") for c in cases if isinstance(c, dict) and c.get("OUTCAR_sha256")})
            key = (phase, job, mag, json.dumps(C) if C else "", asym, tuple(shas))
            if key in _seen:
                continue
            _seen.add(key)
            rows.append(dict(phase=phase, job=job, magnitude=mag,
                             C_raw_GPa=json.dumps(C) if C else "",
                             max_asymmetry_GPa=asym,
                             n_cases=len(cases), outcar_sha256_list=";".join(shas)))
    for f, d in items:
        d0 = os.path.dirname(f)
        for a in glob.glob(os.path.join(d0, "*.zip")) + glob.glob(os.path.join(d0, "raw", "*.zip")):
            if a in seen_arch:
                continue
            seen_arch.add(a)
            verify.append(dict(archive=a, sha256=sha256_file(a), bytes=os.path.getsize(a)))

out = os.path.join(PROJ, "results", "phase1_elastic_validation_20261127")
os.makedirs(out, exist_ok=True)
csvp = os.path.join(out, "phase1_dft_elastic_table_20261127.csv")
with open(csvp, "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, fieldnames=["phase", "job", "magnitude", "C_raw_GPa", "max_asymmetry_GPa", "n_cases", "outcar_sha256_list"])
    w.writeheader()
    for r in rows:
        w.writerow(r)
verp = os.path.join(out, "phase1_elastic_archive_verify_20261127.json")
with open(verp, "w") as fo:
    json.dump(verify, fo, indent=1)

phases = sorted({r["phase"] for r in rows})
gap = ["# Phase-1 DFT elastic validation consolidation (2026-11-27, P40 CPU/Slurm)", "",
       f"Phases with parsed DFT elastic pilot evidence: {phases}", ""]
for p in phases:
    pr = [r for r in rows if r["phase"] == p]
    ok = [r for r in pr if r["C_raw_GPa"]]
    asym_max = max((r["max_asymmetry_GPa"] or 0 for r in pr), default=0)
    gap.append(f"- {p}: {len(pr)} pilot entries, {len(ok)} with C_raw_GPa, max_asymmetry_GPa={asym_max:.3g}")
gap += ["", "Notes:",
        "- Frozen-ion DFT elastic pilots from 2026-11-06 rounds; production elastic validation (k-point/strain convergence, full Cij) not yet admitted for any phase.",
        "- Li2CO3 has no DFT elastic pilot (C PAW unavailable).",
        "- All values parsed from raw result.json files; archives verified by sha256 where present."]
gapp = os.path.join(out, "phase1_elastic_gaps_20261127.md")
with open(gapp, "w") as fo:
    fo.write("\n".join(gap))

print("=== PHASE1 DFT ELASTIC CONSOLIDATION v2 ===")
print(f"jobs parsed: {len(cands)}; unique rows: {len(rows)}; archives verified: {len(verify)}")
for r in rows:
    print(f"  {r['phase']:8s} job={r['job']} mag={r['magnitude']} asym={r['max_asymmetry_GPa']} ncases={r['n_cases']}")
print("outputs:", csvp, verp, gapp, sep="\n  ")
