#!/usr/bin/env python3
"""Pilot multi-objective screening for SEI phase candidates (Phase-1).

Reads results/phase1_evidence_matrix_20261128.json (pilot-level, corrected VRH K/G;
computed 2026-11-28 with the fixed Reuss shear formula) plus an explicit cross-note
provenance dict for barriers recorded outside the evidence matrix (V100 job 511
consolidation). Emits a transparent candidate table: stiffness K, E_young, Pugh G/K,
ductility K/G, migration Ea_min, insulation band gap (None until band-gap extraction
lands), per-phase flags, and a weighted pilot score.

PILOT ONLY. This artifact sorts candidates by an assumed weighting to exercise the
pipeline; it is NOT a verified production ranking. See ADMISSION GATES in the md.
"""
import argparse, csv, json, os
from pathlib import Path

PROJ = '<P40_SERVER_ROOT>/sei_inverse_design'
# barriers recorded outside evidence matrix: phase -> (Ea_eV, provenance)
CROSSNOTE_Ea = {
    'Li2S': (0.305, 'V100 job 511 consolidation (2026-11-27), not yet in evidence matrix'),
}

WEIGHTS = {'stiffness_K': 0.30, 'young_E': 0.00, 'ductility': 0.20,
           'transport': 0.30, 'insulation': 0.20}

def E_young(K, G):
    if not K or not G or G < 0 or (3*K + G) <= 0:
        return None
    return round(9.0*K*G/(3.0*K+G), 3)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--evidence', default=PROJ + '/results/phase1_evidence_matrix_20261128.json')
    ap.add_argument('--gaps', default=PROJ + '/results/phase1_band_gap_pilot_20261128.json')
    ap.add_argument('--caveats', default=PROJ + '/results/phase1_band_gap_caveats_20261128.json')
    ap.add_argument('--out', default=PROJ + '/results/phase1_multiobjective_screening_pilot_20261128')
    ap.add_argument('--label', default='pilot_20261128')
    a = ap.parse_args()
    ev = json.load(open(a.evidence))
    GAP_MAP = {}
    CAVEAT_MAP = {}
    if a.caveats and os.path.exists(a.caveats):
        cj = json.load(open(a.caveats))
        for cr in cj.get('rows', []):
            CAVEAT_MAP[cr['phase']] = cr
    if a.gaps and os.path.exists(a.gaps):
        gj = json.load(open(a.gaps))
        # v1 artifact: per_phase rows carry gap_median_eV directly.
        # v2 artifact: per_phase_mesh rows carry method-B medians per (phase, mesh);
        # aggregate across meshes (median of mesh medians) for the phase-level gap.
        def _fphase(fp_):
            parts = Path(fp_).parts
            if len(parts) >= 4 and parts[-3].startswith('mesh_'):
                return parts[-4]
            return parts[-3].split('_')[0]
        if 'per_phase_mesh' in gj:
            by_phase = {}
            for gr in gj['per_phase_mesh']:
                by_phase.setdefault(gr['phase'], []).append(gr)
            sha_by = {}
            for f in gj.get('files', []):
                ph = _fphase(f['file'])
                sha_by.setdefault(ph, f.get('sha256'))
            for ph, grs in by_phase.items():
                ms = sorted(g['gap_B_median_eV'] for g in grs if g.get('gap_B_median_eV') is not None)
                if not ms:
                    continue
                sp = [g.get('gap_B_spread_eV') for g in grs if g.get('gap_B_spread_eV') is not None]
                GAP_MAP[ph] = {'phase': ph, 'gap_median_eV': ms[len(ms)//2],
                               'gap_spread_eV': max(sp) if sp else None,
                               'representative_sha256': sha_by.get(ph)}
        else:
            for gr in gj.get('per_phase', []):
                if gr.get('gap_median_eV') is not None:
                    GAP_MAP[gr['phase']] = gr
    rows = []
    for p in ev['phases']:
        K = p.get('K_VRH_GPa'); G = p.get('G_VRH_GPa')
        bars = [b for b in (p.get('migration_barriers_eV') or []) if isinstance(b, (int, float)) and b >= 0]
        Ea = min(bars) if bars else None
        row = {
            'phase': p['phase'],
            'label': a.label,
            'K_VRH_GPa': K, 'G_VRH_GPa': G,
            'G_over_K': p.get('G_over_K'),
            'E_young_GPa': E_young(K, G),
            'ductility_K_over_G': round(float(K)/float(G), 4) if (K and G and G > 0) else None,
            'migration_Ea_min_eV': Ea,
            'migration_note': p.get('migration_note', ''),
            'migration_recorded': p.get('migration_recorded', False),
            'gap_eV': None if (p['phase'] in CAVEAT_MAP and not CAVEAT_MAP[p['phase']].get('usable_for_insulation_ranking', True))
                        else (GAP_MAP[p['phase']]['gap_median_eV'] if p['phase'] in GAP_MAP else None),
            'gap_caveat': (CAVEAT_MAP[p['phase']].get('caveat') if p['phase'] in CAVEAT_MAP and not CAVEAT_MAP[p['phase']].get('usable_for_insulation_ranking', True) else None),
            'gap_source': (('pilot 2026-11-28 median over 24 frozen-ion strains; rep OUTCAR sha '
                            + GAP_MAP[p['phase']]['representative_sha256'][:16])
                           if (p['phase'] in GAP_MAP
                               and GAP_MAP[p['phase']].get('representative_sha256'))
                           else 'pending_band_gap_extraction'),
            'gap_spread_eV': GAP_MAP[p['phase']]['gap_spread_eV'] if p['phase'] in GAP_MAP else None,
            'elastic_flag': p.get('elastic_flag'),
            'contact_status': p.get('contact_validation_status'),
            'bulk_E0_per_atom_eV': p.get('bulk_E0_per_atom_eV'),
        }
        if p['phase'] in CROSSNOTE_Ea:
            row['migration_Ea_crossnote_eV'] = CROSSNOTE_Ea[p['phase']][0]
            row['migration_Ea_crossnote_provenance'] = CROSSNOTE_Ea[p['phase']][1]
        else:
            row['migration_Ea_crossnote_eV'] = None
            row['migration_Ea_crossnote_provenance'] = None
        rows.append(row)

    def scoreable(r):
        return (r['K_VRH_GPa'] and r['G_VRH_GPa'] and r['G_VRH_GPa'] > 0
                and r['migration_Ea_min_eV'] is not None)

    sc = [r for r in rows if scoreable(r)]
    if sc:
        Ks = [r['K_VRH_GPa'] for r in sc]
        Es = [r['E_young_GPa'] for r in sc]
        Ds = [r['ductility_K_over_G'] for r in sc]
        As = [r['migration_Ea_min_eV'] for r in sc]
        def norm(x, xs):
            lo, hi = min(xs), max(xs)
            return 0.5 if hi <= lo else (x - lo) / (hi - lo)
        sc_g = [r['gap_eV'] for r in sc]
        use_ins = all(g is not None for g in sc_g) and len(sc_g) == len(sc)
        for r in rows:
            r['scored'] = bool(scoreable(r))
            r['score'] = None; r['score_components'] = None
            r['insulation_used'] = bool(use_ins)
            if scoreable(r):
                comps = {
                    'stiffness_K': round(norm(r['K_VRH_GPa'], Ks), 4),
                    'young_E': round(norm(r['E_young_GPa'], Es), 4),
                    'ductility': round(norm(r['ductility_K_over_G'], Ds), 4),
                    'transport': round(1.0 - norm(r['migration_Ea_min_eV'], As), 4),
                    'insulation': round(norm(r['gap_eV'], sc_g), 4) if use_ins else None,
                }
                s = (WEIGHTS['stiffness_K']*comps['stiffness_K']
                     + WEIGHTS['ductility']*comps['ductility']
                     + WEIGHTS['transport']*comps['transport'])
                if use_ins:
                    s += WEIGHTS['insulation']*comps['insulation']
                r['score'] = round(s, 4)
                r['score_components'] = comps
    else:
        for r in rows:
            r['scored'] = False; r['score'] = None; r['score_components'] = None

    rows.sort(key=lambda r: (-(r['score'] if r['score'] is not None else -1e9), r['phase']))

    outbase = a.out
    os.makedirs(os.path.dirname(outbase), exist_ok=True)
    js = {'label': a.label,
          'created_utc': __import__('datetime').datetime.now(__import__('datetime').timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
          'input': {'evidence_matrix': a.evidence},
          'weights': WEIGHTS,
          'verdict': 'PILOT-LEVEL candidate shortlist exercise; NOT production-verified. Requires admission gates listed in md.',
          'gates_pending': ['elastic k-mesh convergence audit (168 cases, GPU)',
                            'AgF C44<0 stability resolution (audit)',
                            'Li3PO4 Li-vacancy NEB barrier (GPU)',
                            'Li2S barrier re-consolidation (V100 cross-note 0.305 eV)',
                            'Li/Ag bulk elastic references (GPU)',
                            'production band-gap re-extraction from elastic-audit singles (168 cases, GPU); pilot gap from frozen-ion statics done 2026-11-28',
                            'fraction model screening (3 models, GPU)',
                            '10-frame holdout DFT labels (GPU)'],
          'rows': rows}
    json.dump(js, open(outbase + '.json', 'w'), indent=1, ensure_ascii=False)
    with open(outbase + '.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['phase', 'K_VRH_GPa', 'G_VRH_GPa', 'G_over_K', 'E_young_GPa',
                    'ductility_K_over_G', 'migration_Ea_min_eV', 'migration_note',
                    'gap_eV', 'elastic_flag', 'score', 'scored'])
        for r in rows:
            w.writerow([r['phase'], r['K_VRH_GPa'], r['G_VRH_GPa'], r['G_over_K'],
                        r['E_young_GPa'], r['ductility_K_over_G'], r['migration_Ea_min_eV'],
                        r['migration_note'], r['gap_eV'], r['elastic_flag'],
                        r['score'], r['scored']])
    # md
    L = ['# Phase-1 multi-objective screening (PILOT, 2026-11-28)',
         '',
         'Label: ' + a.label + ' | input: results/phase1_evidence_matrix_20261128.json (pilot K/G, ',
         'corrected-VRH formulas; elastic C from 2026-11-06 frozen-ion pilots).',
         '',
         '**PILOT ONLY**: ranked by assumed weights to exercise the pipeline; NOT a verified',
         'production ranking. Weights: stiffness_K=0.30, ductility(K/G)=0.20, transport(1/Ea)=0.30,',
         'insulation=0.20 (active when band gaps present). Normalization min-max over the scored set.'
         '',
         '| phase | K | G | E_young | G/K | K/G | Ea_min(eV) | gap(eV) | elastic | scored | pilot_score |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['phase'],
            ('%.2f' % r['K_VRH_GPa']) if r['K_VRH_GPa'] is not None else '--',
            ('%.2f' % r['G_VRH_GPa']) if r['G_VRH_GPa'] is not None else '--',
            ('%.2f' % r['E_young_GPa']) if r['E_young_GPa'] is not None else '--',
            ('%.3f' % r['G_over_K']) if r['G_over_K'] is not None else '--',
            ('%.2f' % r['ductility_K_over_G']) if r['ductility_K_over_G'] is not None else '--',
            ('%.3f' % r['migration_Ea_min_eV']) if r['migration_Ea_min_eV'] is not None else '--',
            ('%.2f' % r['gap_eV']) if r['gap_eV'] is not None else '--', r['elastic_flag'], 'yes' if r['scored'] else 'no',
            ('%.4f' % r['score']) if r['score'] is not None else '--'))
    L += ['',
          'Cross-note barriers (displayed, NOT scored until consolidated):',
          '']
    for r in rows:
        if r.get('migration_Ea_crossnote_eV') is not None:
            L.append('- %s: %s eV (provenance: %s)' % (r['phase'], r['migration_Ea_crossnote_eV'], r['migration_Ea_crossnote_provenance']))
    L += ['',
          ('Gap caveats (insulation) applied from %s:' % (os.path.basename(a.caveats) if a.caveats else '(none)')), '']
    for r in rows:
        if r.get('gap_caveat'):
            L.append('- %s: gap not usable -> %s' % (r['phase'], r['gap_caveat']))
    L += ['',
          'Notes: AgF C44<0 -> elastically unstable; Li2CO3 excluded (no C PAW); Li/Ag bulk refs pending;',
          'band gaps (electronic insulation): pilot PBE-GGA from frozen-ion statics (median over 24 strains, see results/phase1_band_gap_pilot_20261128.md); production re-extraction pending; multiphase topology (LiF|Li2S, LiF|Li2O)',
          'reported separately in results/phase1_topology_fraction_analysis_*_20261128.',
          '',
          '## Admission gates before this can become the production candidate set',
          '']
    for g in js['gates_pending']:
        L.append('- [ ] ' + g)
    open(outbase + '.md', 'w').write('\n'.join(L) + '\n')
    for ext in ['json', 'csv', 'md']:
        import hashlib
        h = hashlib.sha256(open(outbase + '.' + ext, 'rb').read()).hexdigest()
        print(ext, h)
    print('rows', len(rows), 'scored', sum(1 for r in rows if r['scored']))

if __name__ == '__main__':
    main()
