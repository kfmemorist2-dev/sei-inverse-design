#!/usr/bin/env python3
"""Production band-gap extraction v2 (SEI phase-1 electronic-insulation pillar).

Extends the pilot extractor (v1, 2026-11-28) with:
  * explicit method B (NELECT band-index: VBM=band n_occ, CBM=band n_occ+1, 1-based,
    n_occ=round(NELECT/2) for ISPIN=1) as the primary reported gap, alongside the
    occ>0.5 split (method A) for cross-checking (both agreed to 1e-5 eV on 6 phases
    in job 537);
  * near-metallic flag cb_below_fermi: min over k of E(CBM_bandindex_k) - E_F < 0
    (AgF-like band-overlap detection; AgF showed band 10 dipping ~0.39 eV below E_F);
  * two layouts:
      --layout pilot  legacy deployment/<PhaseDir>/<strain>/OUTCAR (24 statics x 7
                      phases, frozen-ion elastic pilots 2026-11-06);
      --layout audit  production deployment/elastic_conv_audit_v1_20261128/
                      <Phase>/mesh_*/<strain>/OUTCAR (168+ cases, GPU, after 12-01);
  * per-phase (x per-mesh) aggregation and mesh-sensitivity summary (7^3 vs 9^3);
  * --validate-v1 (pilot layout only): sha-matched comparison against the v1 pilot
    artifact results/phase1_band_gap_pilot_20261128.json.

Purely empirical VASP-output parsing; no literature substitution. Zero/None method-B
gap means the sampled mesh shows no resolvable gap (or unparsed).
"""
import argparse, csv, hashlib, json, os, re, sys
from datetime import datetime, timezone
from pathlib import Path

HEAD_RE = re.compile(r'^\s*band No\.\s+band energies\s+occupation')
ROW_RE  = re.compile(r'^\s*(\d+)\s+(-?\d+\.\d+(?:E[+-]?\d+)?)\s+([0-9.]+)\s*$')
FERMI_RE = re.compile(r'E-fermi\s*:\s*(-?[0-9.]+)')
NELECT_RE = re.compile(r'NELECT\s*=\s*([0-9.]+)')
NBND_RE = re.compile(r'NBANDS=\s*(\d+)')
NKPT_RE = re.compile(r'NKPTS\s*=\s*(\d+)')
SPIN_RE = re.compile(r'ISPIN\s*=\s*(\d+)')
SIGMA_RE = re.compile(r'SIGMA\s*=\s*([0-9.]+)')
TOTEN_RE = re.compile(r'free\s+energy\s+TOTEN\s*=\s*(-?[0-9.]+)')

PILOT_DIRS = {
    'Ag2S': 'Ag2S_DFT_elastic_pilot_P40_v1_20261106',
    'AgF': 'AgF_DFT_elastic_pilot_P40_v1_20261106',
    'Li2O': 'Li2O_DFT_elastic_pilot_P40_v1_20261106',
    'Li2S': 'Li2S_DFT_elastic_pilot_P40_v1_20261106',
    'Li3N': 'Li3N_DFT_elastic_pilot_P40_v1_20261106',
    'Li3PO4': 'Li3PO4_DFT_elastic_pilot_P40_v1_20261106',
    'LiF': 'LiF_DFT_elastic_pilot_P40_v1_20261106',
}
SHORT = {v: k for k, v in PILOT_DIRS.items()}
AUDIT_PHASES = ['Ag2S', 'AgF', 'Li2O', 'Li2S', 'Li3N', 'Li3PO4', 'LiF']


def parse_blocks(text):
    """Return list of k-blocks; each block = list of (index, energy, occ)."""
    lines = text.split('\n')
    blocks, cur = [], None
    for ln in lines:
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
    """Return ((va,ca,ga),(vb,cb,gb),occ_stats) with A=occ>0.5, B=band-index."""
    vs_a, cs_a, vs_b, cs_b = [], [], [], []
    occ_n, vbm_occ_max, cbm_occ_min = [], 0.0, 2.0
    for b in blocks:
        occ_n.append(sum(1 for (_i, _e, o) in b if o > 0.5))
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
    return ((va, ca, ga), (vb, cb, gb),
            {'occ_count_per_k': occ_n,
             'vbm_occ_max': round(vbm_occ_max, 4),
             'cbm_occ_min': round(cbm_occ_min, 4)})


def analyze(path):
    raw = Path(path).read_bytes()
    text = raw.decode('utf-8', errors='replace')
    m = NKPT_RE.search(text); nkpt = int(m.group(1)) if m else None
    m = NBND_RE.search(text); nb = int(m.group(1)) if m else None
    m = NELECT_RE.search(text); nelect = float(m.group(1)) if m else None
    m = SPIN_RE.search(text); ispin = int(m.group(1)) if m else None
    m = SIGMA_RE.search(text); sigma = float(m.group(1)) if m else None
    f = FERMI_RE.search(text); efermi = float(f.group(1)) if f else None
    totens = [float(x) for x in TOTEN_RE.findall(text)]
    blocks = parse_blocks(text)
    rec = {'file': str(path), 'bytes': len(raw),
           'sha256': hashlib.sha256(raw).hexdigest(),
           'nkpts_header': nkpt, 'nbands_header': nb, 'nelect': nelect,
           'ispin': ispin, 'sigma': sigma,
           'e_fermi_eV': efermi,
           'toten_last_eV': totens[-1] if totens else None,
           'issues': [], 'parse_fail': False}
    if not blocks:
        rec['issues'].append('no band blocks parsed')
        rec['parse_fail'] = True
        return rec
    # final SCF eigenvalue step (identical selection to pilot v1)
    step = 1
    if nkpt and len(blocks) > nkpt:
        n_full = (len(blocks) // nkpt) * nkpt
        tail = blocks[n_full:]
        if tail:
            rec['issues'].append('trailing incomplete step blocks=%d' % len(tail))
        blocks = blocks[n_full - nkpt:] if n_full >= nkpt else blocks
        step = n_full // nkpt
    if nb and any(len(b) != nb for b in blocks):
        rec['issues'].append('block band-count mismatch: %s' % sorted(set(len(b) for b in blocks)))
    if nkpt and len(blocks) != nkpt:
        rec['issues'].append('final step has %d blocks, header NKPTS=%s' % (len(blocks), nkpt))
    rec['scf_steps_in_file'] = step
    rec['k_blocks_used'] = len(blocks)
    if nelect is None:
        rec['issues'].append('NELECT not found; method B unavailable')
        n_occ = None
    else:
        n_occ = int(round(nelect / 2.0))
    if ispin != 1 and ispin is not None:
        rec['issues'].append('ISPIN=%s (method B assumes ISPIN=1)' % ispin)
    if n_occ is None:
        rec['issues'].append('gaps not computed (no NELECT)')
        rec['method'] = 'unparsed'
        return rec
    (va, ca, ga), (vb, cb, gb), occ = gaps_from_blocks(blocks, n_occ)
    n_occ_emp = occ['occ_count_per_k']
    rec.update({'n_occ_expect': n_occ,
                'n_occ_emp_unique': sorted(set(n_occ_emp)) if n_occ_emp else [],
                'vbm_occ_max': occ['vbm_occ_max'], 'cbm_occ_min': occ['cbm_occ_min'],
                'E_VBM_A_eV': va, 'E_CBM_A_eV': ca, 'gap_A_eV': ga,
                'E_VBM_B_eV': vb, 'E_CBM_B_eV': cb, 'gap_B_eV': gb})
    if va is not None and vb is not None:
        rec['gap_delta_B_minus_A_eV'] = round(gb - ga, 5)
    if gb is not None:
        cs_b = None
        # recompute per-k CBM-by-index minimum to flag near-metallic band overlap
        mincb_ef = None
        cbmin = None
        for b in blocks:
            if len(b) >= n_occ + 1:
                e = b[n_occ][1]
                if cbmin is None or e < cbmin:
                    cbmin = e
        if efermi is not None and cbmin is not None:
            mincb_ef = round(cbmin - efermi, 5)
        rec['min_E_CBM_B_minus_EF_eV'] = mincb_ef
        rec['cb_below_fermi'] = bool(mincb_ef is not None and mincb_ef < 0)
    if n_occ_emp and sorted(set(n_occ_emp)) != [n_occ]:
        rec['issues'].append('empirical occ>0.5 count %s != n_occ %d' % (sorted(set(n_occ_emp)), n_occ))
    if occ['vbm_occ_max'] < 1.9:
        rec['issues'].append('VBM occupancy low %.3f (smearing?)' % occ['vbm_occ_max'])
    if occ['cbm_occ_min'] > 0.1:
        rec['issues'].append('CBM occupancy high %.3f (smearing?)' % occ['cbm_occ_min'])
    rec['verdict'] = 'OK'
    if rec.get('cb_below_fermi'):
        rec['verdict'] = 'NEAR_METALLIC'
    if rec['issues']:
        rec['verdict'] += '+WARN'
    rec['method'] = ('A=occ>0.5 split; B=NELECT band-index (n_occ=round(NELECT/2), '
                     'VBM=band n_occ, CBM=band n_occ+1); primary=method B; '
                     'cb_below_fermi=min_k E(CBM_B)-E_F<0 (AgF-like near-metallic)')
    return rec


def med(xs):
    if not xs:
        return None
    xs = sorted(xs)
    return xs[len(xs) // 2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--layout', choices=['pilot', 'audit'], default='audit')
    ap.add_argument('--root',
                    default='<P40_SERVER_ROOT>/sei_inverse_design/deployment/elastic_conv_audit_v1_20261128')
    ap.add_argument('--phases', nargs='*',
                    default=['Ag2S', 'AgF', 'Li2O', 'Li2S', 'Li3N', 'Li3PO4', 'LiF'])
    ap.add_argument('--out',
                    default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_production_v2_20261128')
    ap.add_argument('--validate-v1',
                    default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_pilot_20261128.json')
    ap.add_argument('--check-only', action='store_true')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()

    if a.selftest:
        lines = [' vasp.6.4.2 synthetic',
                 '   ISPIN = 1', '   NBANDS=      8', '   NKPTS =      2',
                 '   NELECT =      8.0000', '   SIGMA = 0.05',
                 ' E-fermi :   0.5000']
        for ki, (vbm, cbm) in enumerate([(-2.0, 3.0), (-1.5, 3.2)]):
            lines.append('  band No.  band energies     occupation ')
            for i in range(1, 9):
                e = vbm if i <= 4 else cbm
                o = 2.0 if i <= 4 else 0.0
                lines.append('%6d %18.6f %10.5f' % (i, e, o))
        lines += ['  free  energy   TOTEN  =       -1.00000000 eV']
        tmp = '/tmp/synthetic_gap_v2_selftest_20261128/OUTCAR'
        os.makedirs(os.path.dirname(tmp), exist_ok=True)
        with open(tmp, 'w') as fo:
            fo.write('\n'.join(lines) + '\n')
        rec = analyze(tmp)
        ok = (rec['E_VBM_B_eV'] == -1.5 and rec['E_CBM_B_eV'] == 3.0
              and abs(rec['gap_B_eV'] - 4.5) < 1e-9
              and abs(rec['gap_A_eV'] - 4.5) < 1e-9
              and rec['cb_below_fermi'] is False
              and rec['n_occ_expect'] == 4 and rec['n_occ_emp_unique'] == [4])
        json.dump({'selftest_pass': bool(ok), **rec},
                  open('/tmp/synthetic_gap_v2_selftest_20261128/result.json', 'w'), indent=1)
        print('SELFTEST_PASS' if ok else ('SELFTEST_FAIL ' + json.dumps(rec)))
        return 0 if ok else 1

    root = Path(a.root)
    if a.layout == 'pilot':
        root = Path('<P40_SERVER_ROOT>/sei_inverse_design/deployment')
        files = []
        for short in a.phases:
            d = root / PILOT_DIRS[short]
            files += [f for f in sorted(d.glob('*/OUTCAR'))]
    else:
        files = []
        for short in a.phases:
            d = root / short
            files += [f for f in sorted(d.glob('mesh_*/*/OUTCAR'))]

    if a.check_only:
        print('layout=%s root=%s' % (a.layout, root))
        print('planned_files', len(files))
        by = {}
        for f in files:
            if a.layout == 'pilot':
                key = SHORT.get(f.parent.parent.name, f.parent.parent.name)
            else:
                key = f.parent.parent.parent.name
            by[key] = by.get(key, 0) + 1
        for k in sorted(by):
            print('  %-8s %d' % (k, by[k]))
        return 0

    recs = [analyze(f) for f in files]

    # group per phase (+mesh)
    groups = {}
    order = []
    for r in recs:
        p = Path(r['file'])
        if a.layout == 'pilot':
            ph = SHORT.get(p.parent.parent.name, p.parent.parent.name)
            mesh = None
        else:
            ph = p.parent.parent.parent.name
            mesh = p.parent.parent.name
        key = (ph, mesh)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(r)

    v1ref = None
    if a.layout == 'pilot' and a.validate_v1 and os.path.exists(a.validate_v1):
        dj = json.load(open(a.validate_v1))
        v1ref = {f['sha256']: f for f in dj.get('files', []) if 'sha256' in f}

    rows = []
    for key in order:
        ph, mesh = key
        gs = groups[key]
        gb = [r['gap_B_eV'] for r in gs if r.get('gap_B_eV') is not None]
        ga = [r['gap_A_eV'] for r in gs if r.get('gap_A_eV') is not None]
        deltas = [r['gap_delta_B_minus_A_eV'] for r in gs if r.get('gap_delta_B_minus_A_eV') is not None]
        n_met = sum(1 for r in gs if r.get('cb_below_fermi'))
        n_parsed = sum(1 for r in gs if not r['parse_fail'])
        n_ok = sum(1 for r in gs if r['verdict'].startswith('OK'))
        issues = []
        for r in gs:
            for it in r['issues']:
                issues.append((os.path.basename(os.path.dirname(os.path.dirname(r['file'])))
                               if a.layout == 'audit' else os.path.basename(os.path.dirname(r['file'])),
                               it))
        row = {
            'phase': ph,
            'mesh': mesh,
            'n_outcar': len(gs),
            'n_parsed_ok': n_parsed,
            'n_verdict_OK': n_ok,
            'gap_B_median_eV': round(med(gb), 5) if gb else None,
            'gap_B_min_eV': round(min(gb), 5) if gb else None,
            'gap_B_max_eV': round(max(gb), 5) if gb else None,
            'gap_B_spread_eV': round(max(gb) - min(gb), 5) if gb else None,
            'gap_A_median_eV': round(med(ga), 5) if ga else None,
            'delta_AB_median_eV': round(med(deltas), 5) if deltas else None,
            'n_cb_below_fermi': n_met,
            'issues': issues[:8],
        }
        if v1ref is not None:
            matched = 0
            max_delta = None
            for r in gs:
                ref = v1ref.get(r['sha256'])
                if ref and r.get('gap_A_eV') is not None and ref.get('gap_fundamental_eV') is not None:
                    matched += 1
                    dd = abs(r['gap_A_eV'] - ref['gap_fundamental_eV'])
                    max_delta = dd if max_delta is None else max(max_delta, dd)
            row['v1_sha_matched'] = matched
            row['v1_max_abs_delta_gapA_eV'] = (round(max_delta, 9) if max_delta is not None else None)
        rows.append(row)

    # mesh sensitivity (audit layout)
    mesh_sens = None
    if a.layout == 'audit':
        per_phase = {}
        for r in rows:
            per_phase.setdefault(r['phase'], {})[r['mesh']] = r['gap_B_median_eV']
        mesh_sens = []
        for ph, m in sorted(per_phase.items()):
            vals = {k: v for k, v in m.items() if v is not None}
            if len(vals) < 2:
                continue
            meds = sorted(vals.items())
            deltas = [abs(vals[x] - vals[y]) for (x, vx) in meds for (y, vy) in meds if x < y]
            mesh_sens.append({'phase': ph, 'mesh_medians_eV': vals,
                              'max_abs_mesh_delta_eV': round(max(deltas), 5) if deltas else None,
                              'n_meshes': len(vals)})

    js = {
        'label': 'band_gap_production_v2_20261128',
        'created_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        'layout': a.layout,
        'method': ('parse final SCF eigenvalue blocks (ISPIN=1 statics, ISMEAR=0 SIGMA=0.05); '
                   'primary gap = method B (NELECT band-index: n_occ=round(NELECT/2), '
                   'VBM=band n_occ, CBM=band n_occ+1); method A (occ>0.5 split) recorded for '
                   'cross-check; cb_below_fermi near-metallic flag = min_k E(CBM_B)-E_F<0. '
                   'No literature substitution.'),
        'phases': a.phases,
        'per_phase_mesh': rows,
        'mesh_sensitivity': mesh_sens,
        'files': recs,
    }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(js, open(a.out + '.json', 'w'), indent=1, ensure_ascii=False)
    with open(a.out + '.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['phase', 'mesh', 'strain_dir', 'gap_A_eV', 'gap_B_eV', 'delta_B-A_eV',
                    'cb_below_fermi', 'verdict', 'n_occ_expect', 'n_occ_emp_unique',
                    'E_fermi_eV', 'sha256'])
        for r in sorted(recs, key=lambda x: x['file']):
            p = Path(r['file'])
            strain = p.parent.name
            mesh = p.parent.parent.name if a.layout == 'audit' else ''
            ph = p.parent.parent.parent.name if a.layout == 'audit' else p.parent.parent.name
            w.writerow([ph, mesh, strain,
                        r.get('gap_A_eV'), r.get('gap_B_eV'), r.get('gap_delta_B_minus_A_eV'),
                        r.get('cb_below_fermi'), r['verdict'],
                        r.get('n_occ_expect'), r.get('n_occ_emp_unique'),
                        r.get('e_fermi_eV'), r['sha256']])
    L = ['# SEI phase-1 band-gap production extractor v2 (electronic insulation pillar)',
         '',
         'Layout: %s (root %s)' % (a.layout, root),
         'Method: primary gap = method B (NELECT band-index); method A (occ>0.5) recorded;',
         'near-metallic flag cb_below_fermi = min_k E(CBM_B)-E_F < 0 (AgF-like detection).',
         'Purely empirical OUTCAR parsing; no literature substitution.',
         '',
         '| phase | mesh | n | parsed_ok | verdict_OK | gap_B_median | gap_B_spread | gap_A_median | delta_AB_median | n_cb_below_fermi |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['phase'], r['mesh'] or '--',
            r['n_outcar'], r['n_parsed_ok'], r['n_verdict_OK'],
            ('%.4f' % r['gap_B_median_eV']) if r['gap_B_median_eV'] is not None else '--',
            ('%.4f' % r['gap_B_spread_eV']) if r['gap_B_spread_eV'] is not None else '--',
            ('%.4f' % r['gap_A_median_eV']) if r['gap_A_median_eV'] is not None else '--',
            ('%.5f' % r['delta_AB_median_eV']) if r['delta_AB_median_eV'] is not None else '--',
            r['n_cb_below_fermi']))
    if v1ref is not None:
        L += ['', 'v1 validation (sha-matched vs results/phase1_band_gap_pilot_20261128.json):']
        for r in rows:
            L.append('- %s: matched %s, max |gapA-v1| = %s eV' % (
                r['phase'], r.get('v1_sha_matched', '--'),
                r.get('v1_max_abs_delta_gapA_eV', '--')))
    if mesh_sens:
        L += ['', 'Mesh sensitivity (audit layout):']
        for m in mesh_sens:
            L.append('- %s: %s max |mesh delta| = %s eV' % (
                m['phase'], m['mesh_medians_eV'], m['max_abs_mesh_delta_eV']))
    L += ['',
          'Notes: verdict OK = parsed with no issues; NEAR_METALLIC = method-B conduction band dips',
          'below E_F at some k (insulation gap NOT usable, cf. AgF caveat); +WARN = non-fatal parsing',
          'or occupancy warnings. Production run = audit layout after the GPU elastic audit (12-01).',
          'Pilot-PBE-GGA values systematically underestimate experiments; used only for relative',
          'insulation ranking, to be cross-checked against HSE06 where available.',
          '']
    open(a.out + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'csv', 'md']:
        h = hashlib.sha256(open(a.out + '.' + ext, 'rb').read()).hexdigest()
        print(ext, h)
    print('layout', a.layout, 'total_files', len(recs), 'parsed_ok',
          sum(1 for r in recs if not r['parse_fail']), 'groups', len(rows))


if __name__ == '__main__':
    sys.exit(main())