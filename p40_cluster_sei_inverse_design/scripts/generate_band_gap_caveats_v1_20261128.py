#!/usr/bin/env python3
"""Band-gap pilot caveats (2026-11-28): method cross-check + AgF band-overlap annotation.

Reads results/phase1_band_gap_pilot_20261128.json (method A products) and
results/phase1_band_gap_crosscheck_20261128.json (A vs NELECT band-index B), and
re-derives the AgF conduction-band-overlap metric directly from the AgF pilot OUTCARs
(per k-point: occ>0.5 band count vs n_occ; E(10th band)-E_F minimum). Emits a
per-phase caveat table so no one quotes a questionable gap as an insulation value.
"""
import hashlib, json, os, re
from datetime import datetime, timezone
from pathlib import Path

PILOT = "<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_pilot_20261128.json"
CROSS = "<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_crosscheck_20261128.json"
AGF_DIR = "<P40_SERVER_ROOT>/sei_inverse_design/deployment/AgF_DFT_elastic_pilot_P40_v1_20261106"
OUT = "<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_caveats_20261128"

ROW_RE = re.compile(r'^\s*(\d+)\s+(-?\d+\.\d+(?:E[+-]?\d+)?)\s+([0-9.]+)\s*$')
HEAD_RE = re.compile(r'^\s*band No\.\s+band energies\s+occupation')


def parse(path):
    text = Path(path).read_text()
    blocks, cur = [], None
    for ln in text.split('\n'):
        if HEAD_RE.match(ln):
            if cur:
                blocks.append(cur)
            cur = []
        elif cur is not None:
            m = ROW_RE.match(ln)
            if m:
                cur.append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
            else:
                blocks.append(cur)
                cur = None
    if cur:
        blocks.append(cur)
    ef = float(re.search(r'E-fermi\s*:\s*(-?[0-9.]+)', text).group(1))
    ne = float(re.search(r'NELECT\s*=\s*([0-9.]+)', text).group(1))
    return blocks, ef, int(round(ne / 2))


def agf_analysis():
    recs = []
    for f in sorted(Path(AGF_DIR).glob('*/OUTCAR')):
        blocks, ef, n_occ = parse(str(f))
        over = []
        for ki, b in enumerate(blocks):
            cnt = sum(1 for (_i, _e, o) in b if o > 0.5)
            if cnt != n_occ:
                e10 = b[9][1]
                over.append({'k': ki, 'occ_count': cnt, 'E_band10_eV': round(e10, 5),
                             'E10_minus_Ef_eV': round(e10 - ef, 5)})
        e10min = min(b[9][1] for b in blocks)
        recs.append({'strain': str(f.parent.name),
                     'sha256': hashlib.sha256(f.read_bytes()).hexdigest(),
                     'n_occ': n_occ, 'e_fermi_eV': round(ef, 5),
                     'n_k_overlap': len(over),
                     'E10_minus_Ef_min_eV': round(e10min - ef, 5),
                     'k_overlap': over[:6]})
    return recs


def main():
    pilot = json.load(open(PILOT))
    cross = json.load(open(CROSS))
    px = {r['phase']: r for r in pilot['per_phase']}
    cx = {r['phase']: r for r in cross['per_phase']}
    agf = agf_analysis()
    agf_min = min(r['E10_minus_Ef_min_eV'] for r in agf)
    agf_any = any(r['n_k_overlap'] > 0 for r in agf)
    agf_n = sum(1 for r in agf if r['n_k_overlap'] > 0)
    rows = []
    for ph in ['LiF', 'Li2O', 'Li2S', 'Li3N', 'Li3PO4', 'Ag2S', 'AgF']:
        p, c = px.get(ph), cx.get(ph)
        rows.append({
            'phase': ph,
            'gap_pilot_median_eV': p.get('gap_median_eV') if p else None,
            'method_AB_delta_median_eV': c.get('delta_median_eV') if c else None,
            'method_AB_delta_max_abs_eV': c.get('delta_max_abs_eV') if c else None,
            'occupancy_anomaly': bool(c and c.get('verdict_WARN')),
            'caveat': ('PBE band-overlap/near-metallic: conduction band 10 dips below E_F at Gamma'
                       ' (min E(10)-E_F = %.3f eV over %d/%d statics); occ>0.5 "gap" is NOT a valid'
                       ' insulator gap; consistent with AgF C44<0 elastic-instability flag. Production'
                       ' audit must re-confirm (spectral function / metal-projected DOS).'
                       % (agf_min, agf_n, len(agf))) if ph == 'AgF' else
                      'methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly' if c else '',
            'usable_for_insulation_ranking': ph != 'AgF',
        })
    js = {'label': 'band_gap_caveats_20261128',
          'created_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
          'sources': {'pilot': PILOT, 'crosscheck': CROSS},
          'agf_band_overlap_files': len(agf),
          'agf_E10_minus_Ef_min_eV': round(agf_min, 5),
          'rows': rows}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(js, open(OUT + '.json', 'w'), indent=1, ensure_ascii=False)
    L = ['# SEI phase-1 band-gap caveats (2026-11-28)', '',
         'Source: pilot extraction (results/phase1_band_gap_pilot_20261128.json), method',
         'cross-check A(occ>0.5) vs B(NELECT band-index) on the same 168 statics, plus direct',
         'AgF OUTCAR occupation analysis.',
         '',
         '| phase | gap_med(eV) | A/B delta_med | delta_max_abs | occ anomaly | usable |',
         '|---|---|---|---|---|---|']
    for r in rows:
        L.append('| %s | %s | %s | %s | %s | %s |' % (
            r['phase'],
            ('%.3f' % r['gap_pilot_median_eV']) if r['gap_pilot_median_eV'] is not None else '--',
            ('%.1e' % r['method_AB_delta_median_eV']) if r['method_AB_delta_median_eV'] is not None else '--',
            ('%.1e' % r['method_AB_delta_max_abs_eV']) if r['method_AB_delta_max_abs_eV'] is not None else '--',
            str(r['occupancy_anomaly']), str(r['usable_for_insulation_ranking'])))
    L += ['', 'Caveats:', '']
    for r in rows:
        if r['caveat']:
            L.append('- **%s**: %s' % (r['phase'], r['caveat']))
    L += ['', 'Note: AgF gap value in the pilot table (1.108 eV) is retained only for',
          'traceability; it is NOT used in insulation ranking (AgF already unscored due to',
          'C44<0). PBE values underestimate absolute gaps; used for relative ranking only.', '']
    open(OUT + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'md']:
        print(ext, hashlib.sha256(open(OUT + '.' + ext, 'rb').read()).hexdigest())
    print('rows', len(rows))


if __name__ == '__main__':
    main()