"""Count imposed Li-site vacancy fractions from preserved model inputs; no carrier statistics."""
from pathlib import Path
from collections import Counter
import hashlib
import json
from ase.io import read

ROOT=Path(__file__).resolve().parents[1]


def model_population(meta,pristine_path,defect_path,metadata_path,repeat=None):
    pristine=read(pristine_path,format='vasp')
    if repeat is not None:pristine=pristine.repeat(repeat)
    defect=read(defect_path,format='vasp')
    before=Counter(pristine.get_chemical_symbols());after=Counter(defect.get_chemical_symbols())
    expected=before.copy();expected['Li']-=1
    if before['Li']<1 or after!=expected or len(defect)!=meta['atoms'] or meta['charge_e']!=-1:
        raise ValueError('Explicit one-Li-vacancy input with conserved framework required')
    fraction=1/before['Li']
    if 'imposed_vacancy_fraction' in meta and abs(meta['imposed_vacancy_fraction']-fraction)>1e-12:
        raise ValueError('Declared fraction does not use pristine Li-site denominator')
    if 'pristine_Li_sites' in meta and meta['pristine_Li_sites']!=before['Li']:
        raise ValueError('Declared pristine Li-site count differs')
    return dict(phase=meta['phase'],pristine_composition=dict(before),defect_composition=dict(after),
        pristine_atoms=len(pristine),defect_atoms=len(defect),pristine_Li_sites=before['Li'],occupied_Li_sites=after['Li'],
        imposed_Li_vacancies=1,imposed_vacancy_fraction_per_Li_site=fraction,defect_charge_e=meta['charge_e'],declared_NELECT=meta['NELECT'],
        equilibrium_vacancy_fraction=None,equilibrium_carrier_density_cm3=None,ionic_conductivity_S_cm=None,
        pristine_count_source='declared_supercell_of_bulk_input_counts_only' if repeat is not None else 'preserved_perfect_reference_POSCAR',
        parent_repeat_for_counts=list(repeat) if repeat is not None else None,
        source_files={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in [pristine_path,defect_path,metadata_path]},
        scope='Imposed input-model composition only; does not newly admit endpoint relaxation, barriers, carrier statistics or conductivity.')


def build_population_models():
    models={}
    for phase,folder in [('LiF','campaigns/transport_endpoints_v2/LiF_VLi_minus1'),
                         ('Li3N','campaigns/transport_endpoints_v2/Li3N_VLi_minus1'),
                         ('Li2O','deployment/Li2O_2x2x2_charged_endpoints_v1')]:
        path=ROOT/folder;metadata=path/'metadata.json';meta=json.loads(metadata.read_text())
        models[phase]=model_population(meta,path/'perfect_reference_POSCAR',path/'initial/POSCAR',metadata)
    path=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1';metadata=path/'metadata.json';meta=json.loads(metadata.read_text())
    models['Li2S']=model_population(meta,ROOT/'campaigns/bulk_pilot_v1/Li2S/POSCAR',path/'initial/POSCAR',metadata,repeat=meta['supercell'])
    metadata=ROOT/'campaigns/remaining_transport_classes_v1/manifest.json';cases=json.loads(metadata.read_text())['cases']
    for phase in ['Li2CO3','Li3PO4']:
        meta=next(v for v in cases if v['case']==phase+'_class0');path=metadata.parent/meta['case']
        models[phase]=model_population(meta,path/'perfect_reference_POSCAR',path/'initial/POSCAR',metadata)
    path=ROOT/'campaigns/diffusion_size_v1/Li2S_3x3x3_VLi_minus1_LF_v2';metadata=path/'metadata.json';meta=json.loads(metadata.read_text())
    larger=model_population(meta,path/'perfect_reference_POSCAR',path/'initial/POSCAR',metadata)
    return dict(primary_models=models,additional_size_models=[larger],
        absent_intrinsic_Li_sites=['AgF','Ag2S'],new_quantum_calculations_launched=False,
        limitation='Fractions use pristine Li sites, not all atoms. Each population is imposed in a periodic input; no equilibrium defect or carrier density is inferred. Different parent cells/charges/settings/networks remain separate.')


if __name__=='__main__':
    result=build_population_models()
    (ROOT/'results/transport_population_metadata.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({phase:dict(Li_sites=row['pristine_Li_sites'],fraction=row['imposed_vacancy_fraction_per_Li_site']) for phase,row in result['primary_models'].items()}))
