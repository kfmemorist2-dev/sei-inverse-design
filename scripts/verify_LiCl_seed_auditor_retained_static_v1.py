"""Exercise the shared raw reader on real neutral LiCl controls, not new defect labels."""
from pathlib import Path
import json,tempfile,zipfile
from audit_LiCl_charged_seed_static_v1 import ROOT,preflight,stage_bytes,static_raw,sha

def main():
    _,_,_,source,_=preflight();receipt=source['source_archive_receipt'];checks=[]
    prefix=source['actual_final_static_XML_member'].rsplit('/final_static/',1)[0]+'/'
    with zipfile.ZipFile(ROOT/receipt['local_file']) as z:
        for label in ['final_static','final_cutoff_control','final_kpoint_control']:
            stage=prefix+label+'/'
            with tempfile.TemporaryDirectory() as tmp:
                expected=Path(tmp)
                for name in ['POSCAR','INCAR','KPOINTS']:(expected/name).write_bytes(z.read(stage+name))
                # These original inputs were separately fully audited at Level1.
                from pymatgen.io.vasp import Incar
                from gamma_mesh_contract import unshifted_gamma_mesh
                inc=Incar.from_file(expected/'INCAR');mesh=unshifted_gamma_mesh((expected/'KPOINTS').read_text())
                meta=dict(ENCUT_eV=inc['ENCUT'],kmesh=mesh,atoms=2,charge_e=0,NELECT=10)
                raw=stage_bytes(z,stage);q=static_raw(raw,expected,meta,source['actual_PAW_signature'])
                actual=next(r for r in source['raw_checks'] if r['label']==label)
                assert q['XML_sha256']==actual['XML_sha256'] and abs(q['energy_eV']-actual['actual_energy_eV'])<1e-10
                try:static_raw(raw,expected,dict(meta,atoms=53,charge_e=-1,NELECT=268),source['actual_PAW_signature'])
                except ValueError as exc:assert 'Actual quantum state/data differ' in str(exc)
                else:raise AssertionError('Neutral raw incorrectly accepted as the charged model')
                checks.append(dict(stage=label,XML_sha256=q['XML_sha256'],energy_eV=q['energy_eV'],actual_neutral_static_control_raw_reaudited=True,neutral_to_charged_model_mislabel_rejected=True))
    report=dict(retained_neutral_LiCl_controls=checks,charged_outputs_verified=0,new_DFT_calculations=0,new_material_property_labels=0,
        full_new_charged_case_audit_executed=False,auditor_sha256=sha((ROOT/'scripts/audit_LiCl_charged_seed_static_v1.py').read_bytes()),
        static_raw_helper_sha256=sha((ROOT/'scripts/audit_LiF_symmetry_generator_outputs.py').read_bytes()))
    out=ROOT/'results/LiCl_seed_auditor_retained_neutral_static_regression_v1.json'
    if out.exists():raise ValueError('Do not overwrite regression evidence')
    out.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))

if __name__=='__main__':main()
