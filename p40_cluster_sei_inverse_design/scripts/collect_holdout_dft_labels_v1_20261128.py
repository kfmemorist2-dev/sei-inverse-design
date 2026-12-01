#!/usr/bin/env python3
"""Collect holdout-frame GPU single-point results (TOTEN, forces, runtime) into result.json per case."""
import argparse, json, os, re

def parse_outcar(path):
    tot = None; imax = 0.0; n = 0
    for line in open(path):
        m = re.search(r"free  energy   TOTEN\s*=\s*(-?[\d.]+)", line)
        if m:
            tot = float(m.group(1))
        if "total drift" in line or "FORCES: max atom" in line:
            parts = line.split()
            try:
                imax = max(imax, float(parts[-1]))
            except Exception:
                pass
    n = imax = None
    # forces from CONTCAR? use vasprun if present
    return tot, imax

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deployment", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--log", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    log = {}
    if os.path.exists(a.log):
        for line in open(a.log):
            try:
                r = json.loads(line); log[r["case"]] = r
            except Exception:
                pass
    recs = []
    for d in sorted(os.listdir(a.deployment)):
        p = os.path.join(a.deployment, d)
        outcar = os.path.join(p, "OUTCAR")
        if not os.path.isdir(p) or not os.path.exists(outcar):
            continue
        tot, _ = parse_outcar(outcar)
        done = bool(os.path.exists(outcar) and open(outcar).read().count("General timing and accounting informations") > 0)
        r = {"case": d, "vasp_done": done, "energy_eV": tot,
             "job": log.get(d, {})}
        if tot is not None:
            open(os.path.join(a.out, d + "_result.json"), "w").write(json.dumps(r, indent=1))
        recs.append(r)
    json.dump({"cases": recs, "n_done": sum(1 for r in recs if r["vasp_done"]),
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(os.path.join(a.out, "summary.json"), "w"), indent=1, sort_keys=True)
    for r in recs:
        print(r["case"], "done=", r["vasp_done"], "E=", r["energy_eV"])

if __name__ == "__main__":
    main()
