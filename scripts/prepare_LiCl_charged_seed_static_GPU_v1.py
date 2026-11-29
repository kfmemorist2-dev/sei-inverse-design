"""Freeze a q=-1 3x3x3 primitive-cell Li vacancy at the actual LiCl parent."""
from pathlib import Path
import hashlib,json,math,zipfile
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Poscar,Kpoints
from audit_Level1_parent_native_case_v1 import parent_preflight
from audit_vacancy_endpoints import identify_vacancy
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(payload):return hashlib.sha256(payload).hexdigest()

def main():
    _,native,source,parent=parent_preflight();meta=native['metadata'];perfect=Structure.from_str(parent.decode(),fmt='poscar');perfect.make_supercell([3,3,3])
    lithium=[i for i,s in enumerate(perfect) if s.specie.symbol=='Li'];vacancy=lithium[0];seed=perfect.copy();seed.remove_sites([vacancy])
    if len(lithium)!=27 or len(seed)!=53 or seed.composition.get_el_amt_dict()!={'Li':26.0,'Cl':27.0}:raise ValueError('Unexpected vacancy model')
    nelect=sum(3 if s.specie.symbol=='Li' else 7 for s in seed)+1
    if nelect!=268:raise ValueError('Wrong explicit charged electron count')
    identity=identify_vacancy(perfect,seed)
    if identity['vacancy_site_in_pristine']!=vacancy or identity['Li_assignment_max_A']>1e-8:raise ValueError('Input vacancy identity differs')
    out=ROOT/'deployment/LiCl_charged_seed_static_GPU_v1';out.mkdir(exist_ok=False)
    (out/'source_parent_POSCAR').write_bytes(parent);Poscar(perfect).write_file(out/'perfect_reference_POSCAR');Poscar(seed).write_file(out/'charged_seed_POSCAR')
    with zipfile.ZipFile(ROOT/source['source_archive_receipt']['local_file']) as z:
        prefix=source['actual_final_static_XML_member'].rsplit('/',1)[0]+'/'
        incar=Incar.from_str(z.read(prefix+'INCAR').decode())
    records=[]
    for label,cut,mesh in [('reference',750,[5,5,5]),('cut850',850,[5,5,5]),('kfine6',750,[6,6,6])]:
        leaf=out/label;leaf.mkdir();(leaf/'POSCAR').write_bytes((out/'charged_seed_POSCAR').read_bytes())
        values=Incar(dict(incar));values.update(ENCUT=cut,EDIFF=1e-8,NELECT=268,IBRION=-1,ISIF=2,NSW=0,ISYM=0,ISPIN=1,NELM=160,LWAVE=False,LCHARG=False)
        values.write_file(leaf/'INCAR');Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS');normalize_vasp_text_inputs(leaf)
        records.append(dict(label=label,folder=label,ENCUT_eV=cut,kmesh=mesh))
    for name in ['source_parent_POSCAR','perfect_reference_POSCAR','charged_seed_POSCAR']:
        p=out/name;p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    for spec in records:
        if (out/spec['folder']/'POSCAR').read_bytes()!=(out/'charged_seed_POSCAR').read_bytes():raise ValueError('Frozen seed normalization differs')
    audit_path=ROOT/meta['source_Level1_raw_audit'];(out/'source_Level1_raw_audit.json').write_bytes(audit_path.read_bytes())
    for name in ['run_LiCl_charged_seed_static_GPU_v1.py','run_bulk_pilot.py','crystal_level1_contract.py','queue_dedicated_DFT_parity.py','normalize_VASP_text_inputs.py','neb_raw_identity_contract.py']:(out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    metadata=dict(case=meta['case'],phase='LiCl',atoms=53,charge_e=-1,NELECT=268,supercell=[3,3,3],source_work=meta['source_work'],source_parent_CONTCAR_sha256=sha(parent),source_final_static_XML_sha256=meta['source_final_static_XML_sha256'],source_Level1_raw_audit=meta['source_Level1_raw_audit'],source_Level1_raw_audit_sha256=sha(audit_path.read_bytes()),vacancy_site_in_perfect=vacancy,imposed_vacancy_fraction=1/27,input_vacancy_identity=identity,seed_relaxed=False,source_parent_relaxation_repeated=False)
    config=dict(metadata=metadata,records=records,PAW_archive=native['PAW_archive'],PAW_metadata=native['PAW_metadata'],required_GPU_binary_sha256=native['required_GPU_binary_sha256'],actual_charged_XML_PAW_signature=[dict(atomspertype=26,element='Li',valence=3.,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=27,element='Cl',valence=7.,pseudopotential='PAW_PBE Cl 06Sep2000')],force_component_change_limit_eV_A=.01,energy_difference_limit_eV_atom=.001,stress_component_difference_limit_GPa=.05,CPU_scientific_fallback=False,production_transport_admitted=False,original_author_DFT_input_deck_acquired=False,method_scope='Additional pure-bulk charged vacancy pilot using the existing project PAW/PBE contract, not author-original interface input reproduction',limitation='Compensated charged defect at imposed 1/27 vacancy fraction; no equilibrium carrier density, size convergence, stable endpoint, path, barrier, spin stability or conductivity',files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    result=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),actual_source_parent_CONTCAR_sha256=sha(parent),charged_seed_POSCAR_sha256=sha((out/'charged_seed_POSCAR').read_bytes()),static_calls=3,source_parent_reoptimized=False,seed_relaxed=False,submitted=False)
    (ROOT/'results/LiCl_charged_seed_static_preparation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))

if __name__=='__main__':main()
