"""Extract real published benchmarks; enumerate uncomputed interface requests."""
from pathlib import Path
import importlib.metadata
import itertools
import json
import re
import sys
from pypdf import PdfReader
import openpyxl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sei import series_asr

DOI = '10.1038/s41586-025-09675-8'

def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')

def main():
    pdf = ROOT/'references/41586_2025_9675_MOESM1_ESM.pdf'
    reader = PdfReader(pdf)
    pages = [p.extract_text() or '' for p in reader.pages]
    pdf.with_suffix('.txt').write_text('\n'.join(f'=== PAGE {i+1} ===\n{t}' for i,t in enumerate(pages)), encoding='utf-8')
    table = pages[11]
    records = []
    for line in table.splitlines():
        m = re.match(r'^(\w+)\s+(.+?)\s+B/G\s+(\d+\.\d+)\s+(.+?)\s*$', line)
        if m:
            formula, space_group, ratio, ref = m.groups()
            records.append(dict(formula=formula, space_group_reported=space_group,
                                property='B_over_G', value=float(ratio), unit='1',
                                source_doi=DOI, source_locator='Supplementary Table 2; PDF page 12',
                                upstream_reference=ref, label_kind='published_compilation',
                                independent_reproduction=False, training_allowed=False,
                                split='benchmark_only' if 'Ag' in formula else 'reference_only',
                                structure_id=None, stiffness_tensor_GPa=None))
    if len(records) != 32:
        raise ValueError(f'Expected 32 B/G records, extracted {len(records)}')
    save(ROOT/'data/literature_elastic_benchmarks.json', records)

    book_path = ROOT/'references/41586_2025_9675_MOESM2_ESM.xlsx'
    w = openpyxl.load_workbook(book_path, data_only=True, read_only=True)
    sheet = w['Fig.1c']
    rows = list(sheet.values)
    if rows[0] != ('Diffusion coordinate', 'Diffusion barrier (eV)'):
        raise ValueError('Unexpected source data header')
    points = [{'coordinate': float(x), 'relative_energy_eV': float(y),
               'source_cells': f'A{i}:B{i}'} for i,(x,y) in enumerate(rows[1:], 2)]
    e = [p['relative_energy_eV'] for p in points]
    save(ROOT/'data/fig1c_path.json', dict(source_doi=DOI, source_file=book_path.name,
         sheet=sheet.title, points=points, coordinate_unit='unspecified_in_source',
         path_identity='Li2S/Ag2S_interface',
         path_identity_source='https://www.nature.com/articles/s41586-025-09675-8/figures/1',
         forward_barrier_eV=max(e)-e[0], reverse_barrier_eV=max(e)-e[-1],
         calculation_kind='arithmetic_from_published_profile_not_new_NEB'))
    w.close()

    phases = ['LiF','Li2S','Li2O','Li3N','Li2CO3','Li3PO4','Ag2S','AgF']
    existing_path=ROOT/'data/phase_registry.json'
    existing={r['phase_id']:r for r in json.loads(existing_path.read_text())} if existing_path.exists() else {}
    save(existing_path, [existing.get(p,dict(phase_id=p, formula=p,
         structure_path=None, polymorph_status='requires_verified_structure',
         split_group='Ag_holdout' if 'Ag' in p else 'development',
         status='awaiting_structure')) for p in phases])
    hkls = [(1,0,0),(1,1,0),(1,1,1)]
    tasks = []
    for a,b in itertools.combinations(phases, 2):
        for ha,hb in itertools.product(hkls, repeat=2):
            tasks.append(dict(request_id=f'if-{len(tasks)+1:04d}', substrate=a, film=b,
                 substrate_miller=ha, film_miller=hb, status='enumerated_not_built',
                 orientation_policy='exploratory_indices_in_verified_input_cell',
                 split='Ag_holdout' if 'Ag' in a+b else 'development',
                 interface_energy_eV_A2=None, li_barrier_eV=None,
                 structure_path=None, eligible_for_training=False))
    save(ROOT/'data/interface_requests.json', tasks)
    save(ROOT/'data/composite_benchmarks.json', [dict(pair=p,B_GPa=b,G_GPa=g,
         B_over_G_reported=r, B_over_G_from_rounded_moduli=b/g,
         source='SI PDF pages 72-73; Supplementary Fig. 51',
         label_kind='published_SevenNet_MD_VRH', independent_reproduction=False,
         training_allowed=False) for p,b,g,r in [('LiF/Li2S',37.34,21.05,1.77),
             ('Li2S/Ag2S',29.0,13.7,2.12),('LiF/AgF',37.8,13.6,2.78)]])
    save(ROOT/'results/bootstrap_summary.json', dict(
         literature_elastic_records=len(records), interface_requests=len(tasks),
         atomistic_interfaces_built=0, independent_DFT_labels=0, trained_models=0,
         fig1c_forward_barrier_eV=max(e)-e[0],
         unit_examples=dict(asr_20nm_1e_minus8=series_asr([20],[1e-8]),
                            asr_20nm_1e_minus6=series_asr([20],[1e-6]))))
    save(ROOT/'environment.json', dict(python=sys.version, packages={
         p: importlib.metadata.version(p) for p in ['numpy','pymatgen','pymatgen-core','requests','openpyxl','pypdf']}))
    print(f'Extracted {len(records)} published B/G records and {len(points)} profile points; enumerated {len(tasks)} requests.')

if __name__ == '__main__':
    main()
