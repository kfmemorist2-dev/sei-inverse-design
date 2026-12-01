#!/usr/bin/env python3
"""Production band-gap caveats (v2) for SEI phase-1 insulation ranking.

Reads a band-gap v2 extraction artifact (results/phase1_band_gap_production_v2_20261128.json
in production; results/phase1_band_gap_v2_pilot_crossval_20261128.json for validation) and
derives per-phase usable_for_insulation_ranking gates in the schema consumed by
compute_phase1_multiobjective_screening_v1_20261128.py (--caveats):

  usable = has parsed data AND no near-metallic flag in ANY statics (cb_below_fermi=0)
           AND at least one mesh/group yields a method-B median gap.

Conservatively, a phase is NOT usable if any statics show cb_below_fermi (AgF-like
conduction-band-overlap) even if other statics look gapped. No literature substitution.
"""
import argparse, hashlib, json, os
from datetime import datetime, timezone
from pathlib import Path

PHASES = ['Ag2S', 'AgF', 'Li2O', 'Li2S', 'Li3N', 'Li3PO4', 'LiF']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--in', dest='src',
                    default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_production_v2_20261128.json')
    ap.add_argument('--out',
                    default='<P40_SERVER_ROOT>/sei_inverse_design/results/phase1_band_gap_caveats_production_20261128')
    ap.add_argument('--phases', nargs='*', default=PHASES)
    a = ap.parse_args()
    d = json.load(open(a.src))
    files = d.get('files', [])

    rows_out = []
    for ph in a.phases:
        groups = [r for r in d.get('per_phase_mesh', []) if r['phase'] == ph]
        layout = d.get('layout')
        def _ph(f):
            if layout == 'audit':
                return Path(f['file']).parent.parent.parent.name
            return Path(f['file']).parent.parent.name.split('_')[0]
        gfiles = [f for f in files if _ph(f) == ph]
        n_cb = sum(r.get('n_cb_below_fermi', 0) for r in groups)
        n_data = sum(1 for r in groups if r.get('n_parsed_ok', 0) > 0)
        medians = [r.get('gap_B_median_eV') for r in groups]
        medians = [m for m in medians if m is not None]
        dAB = [r.get('delta_AB_median_eV') for r in groups if r.get('delta_AB_median_eV') is not None]
        occ_anomaly = any(
            (f.get('n_occ_emp_unique') or []) and
            sorted(set(f['n_occ_emp_unique'])) != [f.get('n_occ_expect')]
            for f in gfiles)
        min_cb_ef = None
        vals = [f.get('min_E_CBM_B_minus_EF_eV') for f in gfiles
                if f.get('min_E_CBM_B_minus_EF_eV') is not None]
        if vals:
            min_cb_ef = round(min(vals), 5)
        n_statics = sum(r.get('n_outcar', 0) for r in groups)
        usable = (n_data > 0) and (n_cb == 0) and bool(medians)
        gap_v2 = (sorted(m for m in medians)[len([m for m in medians]) // 2] if medians else None)
        if n_cb > 0:
            caveat = ('PBE band-overlap/near-metallic: conduction band dips below E_F '
                      '(min E(CBM_B)-E_F = %s eV over %d statics); occ>0.5 gap NOT a valid '
                      'insulator gap; consistent with elastic-instability flag. Production '
                      'audit must re-confirm (spectral function / metal-projected DOS).'
                      % (min_cb_ef, n_statics))
            usable = False
        elif not medians:
            caveat = 'no usable method-B gap resolved from parsed statics'
            usable = False
        else:
            caveat = ('method B (NELECT band-index) median %s eV across %d statics; '
                      'method A/B delta median %s; no near-metallic flag'
                      % (gap_v2, n_statics, (dAB[0] if dAB else None)))
        row = {
            'phase': ph,
            'gap_v2_median_eV': gap_v2,
            'method_AB_delta_median_eV': dAB[0] if dAB else None,
            'occupancy_anomaly': bool(occ_anomaly),
            'n_groups': len(groups),
            'n_statics': n_statics,
            'n_cb_below_fermi': n_cb,
            'min_E_CBM_B_minus_EF_eV': min_cb_ef,
            'caveat': caveat,
            'usable_for_insulation_ranking': usable,
        }
        rows_out.append(row)

    js = {
        'label': 'band_gap_caveats_production_v2',
        'created_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        'source': a.src,
        'rows': rows_out,
    }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(js, open(a.out + '.json', 'w'), indent=1, ensure_ascii=False)
    L = ['# SEI phase-1 band-gap caveats (production v2)',
         '',
         'Source: %s' % a.src,
         'Rule: usable = parsed data AND zero cb_below_fermi statics AND a method-B median gap.',
         '',
         '| phase | gap_B_median | delta_AB_median | n_statics | n_cb_below_fermi | occupancy_anomaly | usable |',
         '|---|---|---|---|---|---|---|']
    for r in rows_out:
        L.append('| %s | %s | %s | %s | %s | %s | %s |' % (
            r['phase'],
            ('%.4f' % r['gap_v2_median_eV']) if r['gap_v2_median_eV'] is not None else '--',
            r['method_AB_delta_median_eV'], r['n_statics'], r['n_cb_below_fermi'],
            r['occupancy_anomaly'], r['usable_for_insulation_ranking']))
    L += ['', 'Notes: AgF-style cb_below_fermi = method-B conduction band below E_F at any k.',
          'PBE-GGA values; used only for relative insulation ranking; HSE06 cross-check pending.', '']
    open(a.out + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'md']:
        h = hashlib.sha256(open(a.out + '.' + ext, 'rb').read()).hexdigest()
        print(ext, h)
    print('usable:', [r['phase'] for r in rows_out if r['usable_for_insulation_ranking']])


if __name__ == '__main__':
    main()