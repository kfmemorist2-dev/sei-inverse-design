#!/usr/bin/env python3
"""Extract fundamental band-gap estimates from VASP OUTCAR static eigenvalue blocks.

Pilot for SEI phase-1 electronic-insulation pillar. Reads the final (self-consistent)
eigenvalue block set of each ISPIN=1 static OUTCAR and reports, per file:
  E_VBM (max over k of highest occupied band), E_CBM (min over k of lowest
  unoccupied band), gap_fundamental = E_CBM - E_VBM, gap_direct_min over the sampled
  k-mesh, occupation-crossing metallic flag.

Method is purely empirical (parse VASP output; no literature substitution).
Zero/None gap means the sampled mesh shows no resolvable gap with occ>0.5 split.
"""
import argparse, csv, hashlib, json, os, re, sys
from datetime import datetime, timezone
from pathlib import Path

HEAD_RE = re.compile(r'^\s*band No\.\s+band energies\s+occupation')
ROW_RE  = re.compile(r'^\s*(\d+)\s+(-?\d+\.\d+(?:E[+-]?\d+)?)\s+([0-9.]+)\s*$')
FERMI_RE = re.compile(r'E-fermi\s*:\s*(-?[0-9.]+)')
TOTEN_RE = re.compile(r'free\s+energy\s+TOTEN\s*=\s*(-?[0-9.]+)')
NELM_RE = re.compile(r'NBANDS=\s*(\d+)')
NKPT_RE = re.compile(r'NKPTS\s*=\s*(\d+)')
SPIN_RE = re.compile(r'ISPIN\s*=\s*(\d+)')
SIGMA_RE = re.compile(r'SIGMA\s*=\s*([0-9.]+)')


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


def parse_outcar(path):
    raw = Path(path).read_bytes()
    text = raw.decode('utf-8', errors='replace')
    nkpt = None
    m = NKPT_RE.search(text)
    if m:
        nkpt = int(m.group(1))
    nb = None
    m = NELM_RE.search(text)
    if m:
        nb = int(m.group(1))
    ispin = None
    m = SPIN_RE.search(text)
    if m:
        ispin = int(m.group(1))
    sigma = None
    m = SIGMA_RE.search(text)
    if m:
        sigma = float(m.group(1))
    fermis = [float(x) for x in FERMI_RE.findall(text)]
    totens = [float(x) for x in TOTEN_RE.findall(text)]
    blocks = parse_blocks(text)
    rec = {'file': str(path), 'bytes': len(raw),
           'sha256': hashlib.sha256(raw).hexdigest(),
           'nkpts_header': nkpt, 'nbands_header': nb, 'ispin': ispin, 'sigma': sigma,
           'n_blocks': len(blocks),
           'e_fermi_last': fermis[-1] if fermis else None,
           'toten_last': totens[-1] if totens else None,
           'issues': []}
    if not blocks:
        rec['issues'].append('no band blocks parsed')
        rec['algorithm'] = 'unparsed'
        rec['parse_fail'] = True
        return rec
    rec['parse_fail'] = False
    # group last complete SCF step: NKPTS consecutive blocks (or max plausible)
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
    vbm_k, cbm_k, occ_by_k, ncross = [], [], [], 0
    for b in blocks:
        occs = [o for (_i, _e, o) in b]
        occ_by_k.append(occs)
        occ_band = [(i, e, o) for (i, e, o) in b]
        vbm = None
        for i, e, o in occ_band:
            if o > 0.5:
                vbm = (i, e, o)
            else:
                break
        cbm = None
        for i, e, o in occ_band:
            if o <= 0.5:
                cbm = (i, e, o)
                break
        vbm_k.append(vbm)
        cbm_k.append(cbm)
        if vbm and cbm and cbm[1] <= vbm[1]:
            ncross += 1
    vs = [x[1] for x in vbm_k if x]
    cs = [x[1] for x in cbm_k if x]
    directs = [c[1] - v[1] for (v, c) in zip(vbm_k, cbm_k) if v and c]
    vbm = max(vs) if vs else None
    cbm = min(cs) if cs else None
    metallic = (ncross > 0) or (len(cs) < len(blocks)) or (not cs) or (not vs)
    rec['n_k_with_vbm'] = len(vs)
    rec['n_k_with_cbm'] = len(cs)
    rec['n_k_band_crossing'] = ncross
    rec['E_VBM_eV'] = vbm
    rec['E_CBM_eV'] = cbm
    rec['gap_fundamental_eV'] = round(cbm - vbm, 5) if (cbm is not None and vbm is not None) else None
    rec['gap_direct_min_eV'] = round(min(directs), 5) if directs else None
    rec['metallic'] = bool(metallic)
    rec['algorithm'] = 'occ>0.5 split on final SCF step; E_VBM=max_k occ band, E_CBM=min_k unocc band'
    return rec


def phase_of(path, root):
    p = Path(path)
    for parent in p.parents:
        if parent.parent == Path(root):
            return parent.name
    return p.parent.name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default='<P40_SERVER_ROOT>/sei_inverse_design/deployment')
    ap.add_argument('--phases', nargs='*',
                    default=['Ag2S_DFT_elastic_pilot_P40_v1_20261106',
                             'AgF_DFT_elastic_pilot_P40_v1_20261106',
                             'Li2O_DFT_elastic_pilot_P40_v1_20261106',
                             'Li2S_DFT_elastic_pilot_P40_v1_20261106',
                             'Li3N_DFT_elastic_pilot_P40_v1_20261106',
                             'Li3PO4_DFT_elastic_pilot_P40_v1_20261106',
                             'LiF_DFT_elastic_pilot_P40_v1_20261106'])
    ap.add_argument('--out', default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_pilot_20261128')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()

    if a.selftest:
        # synthetic OUTCAR: 2 k-points, 8 bands, VBM=-2.0/-1.5, CBM=3.0/3.2
        lines = [' vasp.6.4.2 synthetic',
                 '   ISPIN = 1',
                 '   NBANDS=      8',
                 '   NKPTS =      2',
                 '   SIGMA = 0.05',
                 ' E-fermi :   0.5000']
        for ki, (vbm, cbm) in enumerate([(-2.0, 3.0), (-1.5, 3.2)]):
            lines.append('  band No.  band energies     occupation ')
            for i in range(1, 9):
                e = vbm if i <= 4 else cbm
                o = 2.0 if i <= 4 else 0.0
                lines.append('%6d %18.6f %10.5f' % (i, e, o))
        lines += ['  free  energy   TOTEN  =       -1.00000000 eV']
        tmp = '/tmp/synthetic_gap_selftest_20261128/OUTCAR'
        os.makedirs(os.path.dirname(tmp), exist_ok=True)
        with open(tmp, 'w') as f:
            f.write('\n'.join(lines) + '\n')
        rec = parse_outcar(tmp)
        ok = (rec['E_VBM_eV'] == -1.5 and rec['E_CBM_eV'] == 3.0
              and abs(rec['gap_fundamental_eV'] - 4.5) < 1e-9
              and abs(rec['gap_direct_min_eV'] - 4.7) < 1e-9
              and rec['metallic'] is False and rec['n_k_band_crossing'] == 0)
        rec['selftest_expected'] = {'E_VBM': -1.5, 'E_CBM': 3.0, 'gap_fundamental': 4.5,
                                    'gap_direct_min': 4.7}
        rec['selftest_pass'] = bool(ok)
        json.dump(rec, open('/tmp/synthetic_gap_selftest_20261128/result.json', 'w'), indent=1)
        print('SELFTEST_PASS' if ok else ('SELFTEST_FAIL ' + json.dumps(rec)))
        return 0 if ok else 1

    files = []
    for ph in a.phases:
        d = Path(a.root) / ph
        for f in sorted(d.glob('*/OUTCAR')):
            files.append(f)
    recs = [parse_outcar(f) for f in files]
    per_phase = {}
    for r in recs:
        ph = phase_of(r['file'], a.root)
        g = r['gap_fundamental_eV']
        d = per_phase.setdefault(ph, {'files': [], 'gaps': [], 'metallic_files': [], 'issues': []})
        d['files'].append(r['file'])
        if g is not None:
            d['gaps'].append(g)
        if r['metallic']:
            d['metallic_files'].append(os.path.basename(os.path.dirname(r['file'])))
        for it in r['issues']:
            d['issues'].append((os.path.basename(os.path.dirname(r['file'])), it))

    SHORT = {'Ag2S_DFT_elastic_pilot_P40_v1_20261106': 'Ag2S',
             'AgF_DFT_elastic_pilot_P40_v1_20261106': 'AgF',
             'Li2O_DFT_elastic_pilot_P40_v1_20261106': 'Li2O',
             'Li2S_DFT_elastic_pilot_P40_v1_20261106': 'Li2S',
             'Li3N_DFT_elastic_pilot_P40_v1_20261106': 'Li3N',
             'Li3PO4_DFT_elastic_pilot_P40_v1_20261106': 'Li3PO4',
             'LiF_DFT_elastic_pilot_P40_v1_20261106': 'LiF'}
    rows = []
    for ph in a.phases:
        d = per_phase.get(ph)
        if not d:
            rows.append({'phase': ph, 'phase_matching_manifest': False})
            continue
        gaps = sorted(d['gaps'])
        n = len(d['files'])
        rep = next((r for r in recs if phase_of(r['file'], a.root) == ph
                    and os.path.basename(os.path.dirname(r['file'])) == 'strain_0.005_0_+1'), None)
        row = {
            'phase': SHORT.get(ph, ph),
            'dir': ph,
            'phase_matching_manifest': True,
            'n_outcar': n,
            'n_parsed_ok': sum(1 for r in recs if phase_of(r['file'], a.root) == ph and not r.get('parse_fail', False)),
            'gap_median_eV': round(gaps[len(gaps)//2], 5) if gaps else None,
            'gap_min_eV': round(gaps[0], 5) if gaps else None,
            'gap_max_eV': round(gaps[-1], 5) if gaps else None,
            'gap_spread_eV': round(gaps[-1] - gaps[0], 5) if gaps else None,
            'gap_strain0005_0_eV': rep['gap_fundamental_eV'] if rep else None,
            'gap_direct_min_median_eV': None,
            'E_VBM_representative_eV': rep['E_VBM_eV'] if rep else None,
            'E_CBM_representative_eV': rep['E_CBM_eV'] if rep else None,
            'e_fermi_representative_eV': rep['e_fermi_last'] if rep else None,
            'representative_sha256': rep['sha256'] if rep else None,
            'metallic_any': bool(d['metallic_files']),
            'metallic_files': d['metallic_files'][:8],
            'issues': d['issues'][:8],
        }
        dm = [r2['gap_direct_min_eV'] for r2 in recs
              if phase_of(r2['file'], a.root) == ph and r2.get('gap_direct_min_eV') is not None]
        if dm:
            dm = sorted(dm)
            row['gap_direct_min_median_eV'] = round(dm[len(dm)//2], 5)
        rows.append(row)

    js = {
        'label': 'band_gap_pilot_20261128',
        'created_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        'method': 'parse final SCF eigenvalue blocks (occ>0.5 split, ISPIN=1 statics, ISMEAR=0 SIGMA=0.05); '
                  'E_VBM=max_k(occ band), E_CBM=min_k(unocc band); gap_fundamental=E_CBM-E_VBM; '
                  'gap_direct_min=min_k(CBM_k-VBM_k). Strain mesh = 24 statics/phase from frozen-ion '
                  'elastic pilots (2026-11-06, ENCUT=700, GGA=Pe). No literature substitution.',
        'phase_list': a.phases,
        'per_phase': rows,
        'files': recs,
    }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(js, open(a.out + '.json', 'w'), indent=1, ensure_ascii=False)
    with open(a.out + '.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['phase', 'strain_dir', 'E_VBM_eV', 'E_CBM_eV', 'gap_fundamental_eV',
                    'gap_direct_min_eV', 'metallic', 'e_fermi_eV', 'sha256'])
        for r in sorted(recs, key=lambda x: (phase_of(x['file'], a.root), x['file'])):
            w.writerow([phase_of(r['file'], a.root),
                        os.path.basename(os.path.dirname(r['file'])),
                        r['E_VBM_eV'], r['E_CBM_eV'], r['gap_fundamental_eV'],
                        r['gap_direct_min_eV'], r['metallic'], r['e_fermi_last'], r['sha256']])
    L = ['# SEI phase-1 band-gap pilot (electronic insulation pillar)',
         '',
         'Data: final SCF eigenvalue blocks of 24 frozen-ion elastic-pilot statics per phase',
         '(2026-11-06, ENCUT=700, GGA=Pe, ISMEAR=0 SIGMA=0.05, ISPIN=1; k-mesh per phase).',
         'Method: occ>0.5 split. gap_fundamental = min_k(CBM) - max_k(VBM).',
         'PILOT (frozen-ion small cells); production gaps come from the 168-case elastic audit (GPU, after 12-01).',
         '',
         '| phase | n | gap_median | gap_min | gap_max | spread | direct_min_med | metallic_any |',
         '|---|---|---|---|---|---|---|---|']
    for r in rows:
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['phase'],
            r.get('n_outcar', '--'),
            ('%.3f' % r['gap_median_eV']) if r.get('gap_median_eV') is not None else '--',
            ('%.3f' % r['gap_min_eV']) if r.get('gap_min_eV') is not None else '--',
            ('%.3f' % r['gap_max_eV']) if r.get('gap_max_eV') is not None else '--',
            ('%.3f' % r['gap_spread_eV']) if r.get('gap_spread_eV') is not None else '--',
            ('%.3f' % r['gap_direct_min_median_eV']) if r.get('gap_direct_min_median_eV') is not None else '--',
            str(r.get('metallic_any', '--'))))
    L += ['',
          'Representative (strain_0.005_0_+1) details: ']
    for r in rows:
        if 'representative_sha256' not in r:
            continue
        L.append('- %s: VBM=%s, CBM=%s, gap=%s eV, E_fermi=%s eV, OUTCAR sha=%s' % (
            r['phase'], r['E_VBM_representative_eV'], r['E_CBM_representative_eV'],
            r['gap_strain0005_0_eV'], r['e_fermi_representative_eV'], r['representative_sha256']))
    L += ['',
          'Notes: metallic_any = any of the 24 strain statics shows occupation band-crossing / missing CBM.',
          'These gaps are PBE-GGA values (systematically underestimate experiments); used only for relative',
          'insulation ranking within the phase-1 candidate set, to be re-derived from the elastic-audit',
          'singles (production) and cross-checked against HSE06 where available.',
          '']
    open(a.out + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'csv', 'md']:
        h = hashlib.sha256(open(a.out + '.' + ext, 'rb').read()).hexdigest()
        print(ext, h)
    print('total_files', len(recs), 'phases', len(rows))


if __name__ == '__main__':
    sys.exit(main())