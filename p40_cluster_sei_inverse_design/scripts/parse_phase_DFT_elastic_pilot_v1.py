#!/usr/bin/env python3
import argparse, hashlib, json
from pathlib import Path

def parse_last_stress(path):
    line = None
    with open(path, 'r', errors='ignore') as f:
        for row in f:
            if '  in kB ' in row:
                line = row
    if line is None:
        raise ValueError(f'No stress line in {path}')
    return [-0.1 * float(x) for x in line.split()[2:8]]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--deployment', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--job', required=True)
    args = ap.parse_args()
    dep = Path(args.deployment)
    out = []
    by_mag = {}
    for d in sorted(x for x in dep.iterdir() if x.is_dir() and x.name.startswith('strain_')):
        p = d.name.split('_')
        mag = float(p[1]); comp = int(p[2]); sign = int(p[3])
        stress = parse_last_stress(d / 'OUTCAR')
        case = {'case': d.name, 'stress_GPa': stress, 'OUTCAR_sha256': hashlib.sha256((d/'OUTCAR').read_bytes()).hexdigest()}
        by_mag.setdefault(mag, {}).setdefault(comp, {})[sign] = case
    for mag in sorted(by_mag):
        comps = by_mag[mag]
        raw = [[0.0]*6 for _ in range(6)]
        for comp in sorted(comps):
            plus, minus = comps[comp][1], comps[comp][-1]
            for j in range(6):
                raw[comp][j] = (plus['stress_GPa'][j] - minus['stress_GPa'][j]) / (2.0 * mag)
        out.append({'magnitude': mag, 'C_raw_GPa': raw, 'max_asymmetry_GPa': max(abs(raw[i][j]-raw[j][i]) for i in range(6) for j in range(6)), 'cases': [comps[comp][sign] for comp in sorted(comps) for sign in (1,-1)]})
    result = {'job': args.job, 'scope': 'frozen-ion DFT elastic pilot only; not production elastic validation', 'results': out}
    Path(args.output).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
if __name__ == '__main__':
    main()

