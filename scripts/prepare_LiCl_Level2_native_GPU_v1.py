"""Freeze four native-elastic inputs from the audited actual LiCl Level1 parent."""
from pathlib import Path
import hashlib,json,zipfile
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
from native_elastic_contract import native_workflow_from_incar_text
ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    path=ROOT/'results/crystal_Level1_raw_audits/LiCl_COD9008665/job_195113/analysis_v2.json';audit=json.loads(path.read_bytes());receipt=audit['source_archive_receipt'];source=ROOT/receipt['local_file']
    if not audit['raw_level1_parent_and_controls_audit_passed'] or source.stat().st_size!=receipt['bytes'] or sha(source.read_bytes())!=receipt['sha256']:raise ValueError('Actual audited Level1 parent required')
    original=ROOT/audit['package'];source_config=json.loads((original/'manifest.json').read_bytes())
    if sha((original/'manifest.json').read_bytes())!=audit['package_manifest_sha256']:raise ValueError('Source frozen package differs')
    entry=audit['source_case'];out=ROOT/'deployment/LiCl_Level2_native_GPU_v1';out.mkdir(exist_ok=False)
    with zipfile.ZipFile(source) as z:
        parent=z.read(audit['actual_relaxed_parent_CONTCAR_member']);prefix=audit['actual_final_static_XML_member'].rsplit('/',1)[0]+'/'
        incar=Incar.from_str(z.read(prefix+'INCAR').decode());kbase=z.read(prefix+'KPOINTS');kfine=z.read(prefix.replace('final_static/','final_kpoint_control/')+'KPOINTS')
    if sha(parent)!=audit['actual_relaxed_parent_CONTCAR_sha256']:raise ValueError('Actual source parent bytes differ')
    (out/'source_Level1_raw_audit.json').write_bytes(path.read_bytes());records=[]
    for label,cut,mesh,potim,kbytes in [('base015',750,[14,14,14],.015,kbase),('base0075',750,[14,14,14],.0075,kbase),('cut850',850,[14,14,14],.0075,kbase),('kfine17',750,[17,17,17],.0075,kfine)]:
        leaf=out/label;leaf.mkdir();(leaf/'POSCAR').write_bytes(parent);(leaf/'KPOINTS').write_bytes(kbytes)
        values=Incar(dict(incar));values.update(ENCUT=cut,IBRION=6,ISIF=3,NFREE=2,NSW=1,POTIM=potim,EDIFF=1e-8,ISYM=2,LWAVE=False,LCHARG=False,NCORE=1,NPAR=1,KPAR=1);values.write_file(leaf/'INCAR');normalize_vasp_text_inputs(leaf)
        if (leaf/'POSCAR').read_bytes()!=parent:raise ValueError('Parent normalization unexpectedly changed actual bytes')
        if native_workflow_from_incar_text((leaf/'INCAR').read_text())!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):raise ValueError('Unexpected native workflow')
        records.append(dict(label=label,folder=label,ENCUT_eV=cut,kmesh=mesh,POTIM=potim))
    for name in ['run_Level1_parent_native_elastic_GPU_v1.py','run_bulk_pilot.py','qualify_main_native_elastic.py','native_elastic_contract.py','queue_dedicated_DFT_parity.py','normalize_VASP_text_inputs.py','neb_raw_identity_contract.py']:(out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    (out/'sei.py').write_bytes((ROOT/'sei.py').read_bytes())
    meta=dict(case='LiCl_COD9008665',phase='LiCl',atoms=2,charge_e=0,NELECT=10,source_Level1_raw_audit=path.relative_to(ROOT).as_posix(),source_Level1_raw_audit_sha256=sha(path.read_bytes()),source_work='campaigns/crystal_level1_GPU_v1/LiCl_COD9008665/job_195113',parent_CONTCAR_sha256=sha(parent),parent_relaxation_XML_sha256=next(r['XML_sha256'] for r in audit['raw_checks'] if r['label']=='relax2'),source_final_static_XML_sha256=audit['actual_final_static_XML_sha256'],parent_reoptimization_requested=False)
    config=dict(metadata=meta,records=records,workflow=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'),relative_tensor_difference_limit=.05,PAW_archive=source_config['PAW_archive'],PAW_metadata=entry['PAW_metadata'],required_GPU_binary_sha256=source_config['required_GPU_binary_sha256'],host_specific_native_qualification_required=True,CPU_scientific_fallback=False,full_phonon_stability_verified=False,multiobjective_ranking_admitted=False,method_reference='config/transport_elastic_method_contract_v1.json',files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    print(json.dumps(dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),actual_parent_CONTCAR_sha256=sha(parent),native_queries=4,parent_reoptimization_requested=False,submitted=False)))


if __name__=='__main__':main()
