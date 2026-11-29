"""Freeze four LiOH native elastic controls from the actual independently audited parent."""
from pathlib import Path
import hashlib,json,zipfile
from pymatgen.io.vasp import Incar
from audit_closed_level1_GPU_case_v1 import audit_case
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
from native_elastic_contract import native_workflow_from_incar_text
from gamma_mesh_contract import unshifted_gamma_mesh
ROOT=Path(__file__).resolve().parents[1]

def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    path=ROOT/'results/crystal_Level1_raw_audits/LiOH_COD9008958/job_195114/analysis.json'
    audit=json.loads(path.read_bytes());receipt=audit['source_archive_receipt']
    actual=audit_case(ROOT,path.parent/'collection_receipt.json')
    for key in set(actual)|set(audit):
        if key not in {'checked_utc','analyzer_sha256'} and json.dumps(actual[key],sort_keys=True)!=json.dumps(audit[key],sort_keys=True):raise ValueError('Actual source Level1 evidence differs: '+key)
    if not audit['raw_level1_parent_and_controls_audit_passed'] or sha(path.with_suffix('.executed_analyzer.py').read_bytes())!=audit['analyzer_sha256']:raise ValueError('Unaccepted source parent')
    original=ROOT/audit['package'];source_config=json.loads((original/'manifest.json').read_bytes())
    if sha((original/'manifest.json').read_bytes())!=audit['package_manifest_sha256']:raise ValueError('Frozen original source package differs')
    entry=audit['source_case']
    if entry['case']!='LiOH_COD9008958' or entry['atoms']!=6 or entry['NELECT']!=20:raise ValueError('Only actual audited neutral LiOH pilot admitted')
    source=ROOT/receipt['local_file']
    with zipfile.ZipFile(source) as z:
        parent=z.read(audit['actual_relaxed_parent_CONTCAR_member'])
        prefix=audit['actual_final_static_XML_member'].rsplit('/',1)[0]+'/'
        incar=Incar.from_str(z.read(prefix+'INCAR').decode())
        kbase=z.read(prefix+'KPOINTS');kfine=z.read(prefix.replace('final_static/','final_kpoint_control/')+'KPOINTS')
    if sha(parent)!=audit['actual_relaxed_parent_CONTCAR_sha256']:raise ValueError('Actual source parent differs')
    ref=audit['final_reference'];base_cut=ref['ENCUT_eV'];base_mesh=ref['kmesh']
    if base_cut!=950 or base_mesh!=[12,12,10] or unshifted_gamma_mesh(kbase.decode())!=base_mesh or unshifted_gamma_mesh(kfine.decode())!=[14,14,11]:raise ValueError('Actual source converged settings differ')
    out=ROOT/'deployment/LiOH_Level2_native_GPU_v1';out.mkdir(exist_ok=False)
    (out/'source_Level1_raw_audit.json').write_bytes(path.read_bytes());records=[]
    specs=[('base015',base_cut,base_mesh,.015,kbase),('base0075',base_cut,base_mesh,.0075,kbase),
           ('cut_high',base_cut+100,base_mesh,.0075,kbase),('kfine',base_cut,[14,14,11],.0075,kfine)]
    for label,energy,mesh,step,kbytes in specs:
        leaf=out/label;leaf.mkdir();(leaf/'POSCAR').write_bytes(parent);(leaf/'KPOINTS').write_bytes(kbytes)
        values=Incar(dict(incar));values.update(ENCUT=energy,IBRION=6,ISIF=3,NFREE=2,NSW=1,POTIM=step,EDIFF=1e-8,ISYM=2,LWAVE=False,LCHARG=False,NCORE=1,NPAR=1,KPAR=1)
        values.write_file(leaf/'INCAR');normalize_vasp_text_inputs(leaf)
        if (leaf/'POSCAR').read_bytes()!=parent:raise ValueError('Parent normalization changed source bytes')
        actual=Incar.from_file(leaf/'INCAR')
        if native_workflow_from_incar_text((leaf/'INCAR').read_text())!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE') or actual['ENCUT']!=energy or actual['POTIM']!=step or actual['NELECT']!=20 or actual['EDIFF']!=1e-8 or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=mesh:
            raise ValueError('Actual native input protocol differs')
        records.append(dict(label=label,folder=label,ENCUT_eV=energy,kmesh=mesh,POTIM=step))
    for name in ['run_Level1_parent_native_elastic_GPU_v2.py','run_bulk_pilot.py','qualify_main_native_elastic.py','native_elastic_contract.py','queue_dedicated_DFT_parity.py','normalize_VASP_text_inputs.py','neb_raw_identity_contract.py']:
        (out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    (out/'sei.py').write_bytes((ROOT/'sei.py').read_bytes())
    meta=dict(case=entry['case'],phase='LiOH',atoms=6,charge_e=0,NELECT=20,source_Level1_raw_audit=path.relative_to(ROOT).as_posix(),source_Level1_raw_audit_sha256=sha(path.read_bytes()),source_work=audit['actual_relaxed_parent_CONTCAR_member'].rsplit('/relax2/',1)[0],parent_CONTCAR_sha256=sha(parent),parent_relaxation_XML_sha256=next(r['XML_sha256'] for r in audit['raw_checks'] if r['label']=='relax2'),source_final_static_XML_sha256=audit['actual_final_static_XML_sha256'],parent_reoptimization_requested=False)
    config=dict(metadata=meta,records=records,workflow=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'),relative_tensor_difference_limit=.05,PAW_archive=source_config['PAW_archive'],PAW_metadata=entry['PAW_metadata'],required_GPU_binary_sha256=source_config['required_GPU_binary_sha256'],host_specific_native_qualification_required=True,CPU_scientific_fallback=False,full_phonon_stability_verified=False,multiobjective_ranking_admitted=False,dispersion_treatment_verified=False,method_reference='config/transport_elastic_method_contract_v1.json',files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    result=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),actual_parent_CONTCAR_sha256=sha(parent),native_queries=4,parent_reoptimization_requested=False,submitted=False)
    (ROOT/'results/LiOH_Level2_native_preparation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))

if __name__=='__main__':main()
