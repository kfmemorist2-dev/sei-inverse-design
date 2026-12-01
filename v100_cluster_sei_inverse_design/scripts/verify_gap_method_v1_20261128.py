#!/usr/bin/env python3
"""Cross-check band-gap extraction methods on SEI pilot statics (2026-11-28).

Method A (used for results/phase1_band_gap_pilot_20261128.json): occ>0.5 split on the
final SCF eigenvalue block set (VBM_k=last occ>0.5 band, CBM_k=first occ<=0.5 band).

Method B (independent): NELECT band-index method. n_occ = round(NELECT/2) for ISPIN=1;
VBM_k = energy of band n_occ (1-based index n_occ-1), CBM_k = band n_occ+1. No occupation
threshold involved (uses the charge-conservation electron count directly).

Also audits occupations: within each file the number of occ>0.5 bands must be constant
across k-points and equal n_occ (insulator sanity at SIGMA=0.05); reports the max
occupation of the VBM band (should be ~2.0) and min occupation of the CBM band (~0.0).
Report per-file delta A-B; per-phase median deltas.
"""
import argparse, csv, hashlib, json, os, re, sys
from datetime import datetime, timezone
from pathlib import Path

HEAD_RE = re.compile(r'^\s*band No\.\s+band energies\s+occupation')
ROW_RE  = re.compile(r'^\s*(\d+)\s+(-?\d+\.\d+(?:E[+-]?\d+)?)\s+([0-9.]+)\s*$')
FERMI_RE = re.compile(r'E-fermi\s*:\s*(-?[0-9.]+)')
NELM_RE = re.compile(r'NELECT\s*=\s*([0-9.]+)')
NBND_RE = re.compile(r'NBANDS=\s*(\d+)')
NKPT_RE = re.compile(r'NKPTS\s*=\s*(\d+)')
SPIN_RE = re.compile(r'ISPIN\s*=\s*(\d+)')


def parse_blocks(text):
    blocks, cur = [], None
    for ln in text.split('\n'):
        if HEAD_RE.match(ln):
            if cur:
                blocks.append(cur)
            cur = []
            continue
        if cur is not None:
            m = ROW_RE.match(ln)
            if m:
                cur.append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
            else:
                blocks.append(cur)
                cur = None
    if cur is not None:
        blocks.append(cur)
    return blocks


def gaps_from_blocks(blocks, n_occ):
    """Return (vbm_a, cbm_a, vbm_b, cbm_b, occ_stats) with A=occ>0.5, B=band-index."""
    vs_a, cs_a, vs_b, cs_b = [], [], [], []
    occ_n = []          # occ>0.5 count per k
    vbm_occ_max = 0.0   # occupancy at A-VBM (band just below split)
    cbm_occ_min = 2.0   # occupancy at A-CBM
    for b in blocks:
        occ_n.append(sum(1 for (_i, _e, o) in b if o > 0.5))
        # A
        v_a = None
        for i, e, o in b:
            if o > 0.5:
                v_a = (e, o)
            else:
                break
        c_a = None
        for i, e, o in b:
            if o <= 0.5:
                c_a = (e, o)
                break
        if v_a:
            vs_a.append(v_a[0]); vbm_occ_max = max(vbm_occ_max, v_a[1])
        if c_a:
            cs_a.append(c_a[0]); cbm_occ_min = min(cbm_occ_min, c_a[1])
        # B (band index; 1-based): VBM = band n_occ, CBM = band n_occ+1
        if len(b) >= n_occ:
            vs_b.append(b[n_occ - 1][1])
        if len(b) >= n_occ + 1:
            cs_b.append(b[n_occ][1])
    def g(vs, cs):
        if vs and cs:
            return max(vs), min(cs), round(min(cs) - max(vs), 5)
        return None, None, None
    va, ca, ga = g(vs_a, cs_a)
    vb, cb, gb = g(vs_b, cs_b)
    return (va, ca, ga), (vb, cb, gb), {'occ_count_per_k': occ_n,
                                         'vbm_occ_max': round(vbm_occ_max, 4),
                                         'cbm_occ_min': round(cbm_occ_min, 4)}


def analyze(path):
    raw = Path(path).read_bytes()
    text = raw.decode('utf-8', errors='replace')
    m = NKPT_RE.search(text); nkpt = int(m.group(1)) if m else None
    m = NBND_RE.search(text); nb = int(m.group(1)) if m else None
    m = NELM_RE.search(text); nelect = float(m.group(1)) if m else None
    m = SPIN_RE.search(text); ispin = int(m.group(1)) if m else None
    f = FERMI_RE.search(text); efermi = float(f.group(1)) if f else None
    blocks = parse_blocks(text)
    rec = {'file': str(path), 'sha256': hashlib.sha256(raw).hexdigest(),
           'nelect': nelect, 'nbands': nb, 'nkpts': nkpt, 'ispin': ispin,
           'e_fermi_eV': efermi, 'issues': []}
    if nelect is None:
        rec['issues'].append('NELECT not found; method B unavailable')
    if ispin != 1 and ispin is not None:
        rec['issues'].append('ISPIN=%s (method B assumes ISPIN=1)' % ispin)
    if nkpt and len(blocks) != nkpt:
        rec['issues'].append('blocks=%d != NKPTS=%d' % (len(blocks), nkpt))
    n_occ = int(round(nelect / 2.0)) if nelect else None
    ok = False
    if blocks and n_occ is not None:
        (va, ca, ga), (vb, cb, gb), occ = gaps_from_blocks(blocks, n_occ)
        n_occ_emp = occ['occ_count_per_k']
        rec.update({'n_occ_expect': n_occ,
                    'n_occ_emp_unique': sorted(set(n_occ_emp)) if n_occ_emp else [],
                    'vbm_occ_max': occ['vbm_occ_max'], 'cbm_occ_min': occ['cbm_occ_min'],
                    'E_VBM_A_eV': va, 'E_CBM_A_eV': ca, 'gap_A_eV': ga,
                    'E_VBM_B_eV': vb, 'E_CBM_B_eV': cb, 'gap_B_eV': gb})
        if va is not None and vb is not None:
            rec['gap_delta_B_minus_A_eV'] = round(gb - ga, 5)
            ok = True
        if n_occ_emp and sorted(set(n_occ_emp)) != [n_occ]:
            rec['issues'].append('empirical occ>0.5 count %s != n_occ %d' % (sorted(set(n_occ_emp)), n_occ))
        if occ['vbm_occ_max'] < 1.9:
            rec['issues'].append('VBM occupancy low %.3f (smearing?)' % occ['vbm_occ_max'])
        if occ['cbm_occ_min'] > 0.1:
            rec['issues'].append('CBM occupancy high %.3f (smearing?)' % occ['cbm_occ_min'])
    rec['verdict'] = 'OK' if (ok and not rec['issues']) else ('WARN' if ok else 'FAIL')
    return rec


SHORT = {'Ag2S_DFT_elastic_pilot_P40_v1_20261106': 'Ag2S',
         'AgF_DFT_elastic_pilot_P40_v1_20261106': 'AgF',
         'Li2O_DFT_elastic_pilot_P40_v1_20261106': 'Li2O',
         'Li2S_DFT_elastic_pilot_P40_v1_20261106': 'Li2S',
         'Li3N_DFT_elastic_pilot_P40_v1_20261106': 'Li3N',
         'Li3PO4_DFT_elastic_pilot_P40_v1_20261106': 'Li3PO4',
         'LiF_DFT_elastic_pilot_P40_v1_20261106': 'LiF'}


def phase_of(path, root):
    p = Path(path)
    for parent in p.parents:
        if parent.parent == Path(root):
            return SHORT.get(parent.name, parent.name)
    return p.parent.name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default='<P40_SERVER_ROOT>/sei_inverse_design/deployment')
    ap.add_argument('--out', default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_crosscheck_20261128')
    ap.add_argument('--compare', default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_pilot_20261128.json')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        lines = ['   ISPIN = 1', '   NBANDS=      8', '   NKPTS =      2', '   NELECT =      8.0000',
                 ' E-fermi :   0.5000', '  band No.  band energies     occupation ']
        for i in range(1, 9):
            e = -2.0 if i <= 4 else 3.0
            o = 2.0 if i <= 4 else 0.0
            lines.append('%6d %18.6f %10.5f' % (i, e, o))
        lines.append('  band No.  band energies     occupation ')
        for i in range(1, 9):
            e = -1.5 if i <= 4 else 3.2
            o = 2.0 if i <= 4 else 0.0
            lines.append('%6d %18.6f %10.5f' % (i, e, o))
        import tempfile
        p = os.path.join(tempfile.gettempdir(), 'gap_crosscheck_selftest_OUTCAR')
        open(p, 'w').write('\n'.join(lines) + '\n')
        r = analyze(p)
        exp = r['gap_A_eV'] == 4.5 and r['gap_B_eV'] == 4.5 and r['n_occ_expect'] == 4
        js = {'selftest_pass': bool(exp), **r}
        json.dump(js, open(p + '.result.json', 'w'), indent=1)
        print('SELFTEST_PASS' if exp else 'SELFTEST_FAIL ' + json.dumps(js))
        return 0 if exp else 1

    files = sorted(Path(a.root).glob('*/strain_*/OUTCAR'))
    recs = [analyze(str(f)) for f in files]
    rows = []
    for ph in sorted(SHORT.values()):
        rr = [r for r in recs if phase_of(r['file'], a.root) == ph]
        if not rr:
            continue
        ga = sorted(r['gap_A_eV'] for r in rr if r.get('gap_A_eV') is not None)
        gb = sorted(r['gap_B_eV'] for r in rr if r.get('gap_B_eV') is not None)
        d = sorted(r['gap_delta_B_minus_A_eV'] for r in rr if r.get('gap_delta_B_minus_A_eV') is not None)
        rows.append({
            'phase': ph, 'n_files': len(rr),
            'verdict_OK': sum(1 for r in rr if r['verdict'] == 'OK'),
            'verdict_WARN': sum(1 for r in rr if r['verdict'] == 'WARN'),
            'verdict_FAIL': sum(1 for r in rr if r['verdict'] == 'FAIL'),
            'gap_A_median_eV': round(ga[len(ga)//2], 5) if ga else None,
            'gap_B_median_eV': round(gb[len(gb)//2], 5) if gb else None,
            'delta_median_eV': round(d[len(d)//2], 5) if d else None,
            'delta_max_abs_eV': round(max(abs(x) for x in d), 5) if d else None,
            'issues': sorted(set(i for r in rr for i in r['issues'])),
        })
    compare = {}
    if os.path.exists(a.compare):
        cj = json.load(open(a.compare))
        compare = {'source': a.compare,
                   'per_phase': {r['phase']: r for r in cj.get('per_phase', [])}}
    for row in rows:
        c = compare.get('per_phase', {}).get(row['phase'])
        if c:
            row['pilot_json_gap_median_eV'] = c.get('gap_median_eV')
            row['pilot_delta_eV'] = round(row['gap_A_median_eV'] - (c.get('gap_median_eV') or 0), 5) \
                if c.get('gap_median_eV') is not None else None
    js = {'label': 'band_gap_crosscheck_20261128',
          'created_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
          'method': 'A=occ>0.5 split; B=NELECT band-index (n_occ=round(NELECT/2), VBM=band n_occ, CBM=band n_occ+1); same final SCF eigenvalue blocks',
          'per_phase': rows, 'files': recs}
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(js, open(a.out + '.json', 'w'), indent=1, ensure_ascii=False)
    with open(a.out + '.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['phase', 'strain_dir', 'gap_A_eV', 'gap_B_eV', 'delta(B-A)_eV', 'n_occ_expect',
                    'n_occ_emp_unique', 'vbm_occ_max', 'cbm_occ_min', 'verdict', 'sha256'])
        for r in sorted(recs, key=lambda x: (phase_of(x['file'], a.root), x['file'])):
            w.writerow([phase_of(r['file'], a.root), os.path.basename(os.path.dirname(r['file'])),
                        r.get('gap_A_eV'), r.get('gap_B_eV'), r.get('gap_delta_B_minus_A_eV'),
                        r.get('n_occ_expect'), r.get('n_occ_emp_unique'), r.get('vbm_occ_max'),
                        r.get('cbm_occ_min'), r['verdict'], r['sha256']])
    L = ['# SEI phase-1 band-gap cross-check (method A vs method B)', '',
         'A = occ>0.5 split (pilot product); B = NELECT band-index (n_occ=round(NELECT/2));',
         'same 168 frozen-ion statics, final SCF eigenvalue blocks.',
         '',
         '| phase | n | OK/WARN/FAIL | gap_A_med | gap_B_med | delta_med | delta_max_abs | pilot_json_delta |',
         '|---|---|---|---|---|---|---|---|']
    for r in rows:
        L.append('| %s | %s | %s/%s/%s | %s | %s | %s | %s | %s |' % (
            r['phase'], r['n_files'], r['verdict_OK'], r['verdict_WARN'], r['verdict_FAIL'],
            ('%.3f' % r['gap_A_median_eV']) if r['gap_A_median_eV'] is not None else '--',
            ('%.3f' % r['gap_B_median_eV']) if r['gap_B_median_eV'] is not None else '--',
            ('%.5f' % r['delta_median_eV']) if r['delta_median_eV'] is not None else '--',
            ('%.5f' % r['delta_max_abs_eV']) if r['delta_max_abs_eV'] is not None else '--',
            ('%.5f' % r['pilot_delta_eV']) if r.get('pilot_delta_eV') is not None else '--'))
    L += ['', 'Remaining issues:', '']
    for r in rows:
        if r['issues']:
            L.append('- %s: %s' % (r['phase'], '; '.join(r['issues'])))
    L += ['', 'pilot_json_delta = (gap_A_median) - (results/phase1_band_gap_pilot_20261128.json median).',
          'Verdict OK = methods agree and no occupancy anomaly (VBM occ ~2.0, CBM occ ~0.0,',
          'occ>0.5 count == n_occ for all k-points in the file).', '']
    open(a.out + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'csv', 'md']:
        h = hashlib.sha256(open(a.out + '.' + ext, 'rb').read()).hexdigest()
        print(ext, h)
    tot = sum(1 for r in recs if r['verdict'] == 'OK')
    print('files', len(recs), 'verdict_OK', tot, 'WARN', sum(1 for r in recs if r['verdict'] == 'WARN'),
          'FAIL', sum(1 for r in recs if r['verdict'] == 'FAIL'))


if __name__ == '__main__':
    sys.exit(main())