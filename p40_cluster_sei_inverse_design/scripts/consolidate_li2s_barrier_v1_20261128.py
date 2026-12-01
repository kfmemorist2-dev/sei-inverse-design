# -*- coding: utf-8 -*-
"""Consolidate V100 Li2S NEB barrier into the P40 migration evidence + evidence matrix.
Reads no literature; provenance = V100 raw result json/checkpoint/archive (shas pinned)."""
import csv, hashlib, json, os, datetime
PROJ = '<P40_SERVER_ROOT>/sei_inverse_design'
MIG = PROJ + '/results/phase1_migration_evidence_20261127/phase1_migration_surface_table_20261127.csv'
GAPS = PROJ + '/results/phase1_migration_evidence_20261127/phase1_migration_gaps_20261127.md'
LINE = ('Li2S_size_NEB_V100_v2_20261105,M3,0.30532307000004266,0.3053787400000374,,True,False,750,'
        'CI_NEB_complete,result_json,'
        '<V100_SERVER_ROOT>/sei_inverse_design/results/20261107_round11_Li2S_3x3x3_VLi_minus1_NEB_complete.tar.gz,parsed\n')

def sha256f(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()

# 1) append row if missing
txt = open(MIG, encoding='utf-8').read()
if 'Li2S_size_NEB_V100_v2_20261105' in txt:
    print('CSV row already present; skip append')
else:
    with open(MIG, 'a', encoding='utf-8') as f:
        f.write(LINE)
    print('CSV row appended')

# 2) update migration gaps md bullet
g = open(GAPS, encoding='utf-8').read()
oldb = '- Li2S: NO recorded migration barrier.'
newb = ('- Li2S: forward=0.30532307000004266 eV reverse=0.3053787400000374 eV converged=True '
        'job=Li2S_size_NEB_V100_v2_20261105 (V100 3x3x3 VLi-1, NELECT=322, ENCUT=750, kmesh 3x3x3, '
        'finished 2026-11-07T20:27:14Z; result json sha b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30)')
if oldb in g:
    g = g.replace(oldb, newb)
    open(GAPS, 'w', encoding='utf-8').write(g)
    print('gaps md bullet updated')
else:
    print('gaps md bullet not found (already updated?)')

# 3) consolidation record
rec = {
 'phase': 'Li2S',
 'barrier_forward_eV': 0.30532307000004266,
 'barrier_reverse_eV': 0.3053787400000374,
 'force_converged': True,
 'job': 'Li2S_size_NEB_V100_v2_20261105',
 'host': 'V100 (v100_cluster / WSL compute)',
 'run_params': {'supercell': [3, 3, 3], 'atoms': 80, 'charge_e': -1, 'NELECT': 322,
                'ENCUT_eV': 750, 'kmesh': [3, 3, 3], 'hop_distance_A': 2.8497508647895398,
                'EDIFF_eV': 1e-7, 'climb_fmax_eV_A': 0.04,
                'vacancy_site_in_perfect': 0, 'final_vacancy_site_in_perfect': 39,
                'moving_atom_after_removal': 38, 'imposed_vacancy_fraction': 0.018518518518518517},
 'provenance': {
   'result_json': '<V100_SERVER_ROOT>/sei_inverse_design/results/Li2S_size_NEB_V100_v2_20261105_result.json',
   'result_json_sha256': 'b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30',
   'checkpoint': '<V100_SERVER_ROOT>/sei_inverse_design/queue/Li2S_size_NEB_V100_v2_20261105_checkpoint_20261107T211452Z.json',
   'checkpoint_zip': '<V100_SERVER_ROOT>/sei_inverse_design/queue/Li2S_size_NEB_V100_v2_20261105_checkpoint_20261107T211452Z.zip',
   'checkpoint_zip_sha256': '97975785fa6936dd590cebadcf5f66db5a785bc25487c5091395b5ee6552f0de',
   'raw_archive': '<V100_SERVER_ROOT>/sei_inverse_design/results/20261107_round11_Li2S_3x3x3_VLi_minus1_NEB_complete.tar.gz',
   'raw_archive_sha256': '0cd2a95836ab68cb39b01c805b8ea9a82a37fbf39b065edac2aad0a7a3ba6637'},
 'admission': 'NOT production-admitted (size/charge-state/k-convergence/carrier statistics unresolved)',
 'created_utc': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
}
out = PROJ + '/results/phase1_li2s_barrier_consolidation_20261128.json'
json.dump(rec, open(out, 'w'), indent=1, ensure_ascii=False)
print('consolidation record written', out, 'sha', sha256f(out))