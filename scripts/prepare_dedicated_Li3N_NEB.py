from pathlib import Path
import hashlib
import json
import shutil

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/charged_endpoint_pair_audit_v1/Li3N_VLi_minus1'
    audit=json.loads((source/'audit.json').read_text())
    if not audit['ready_for_pilot_NEB']:raise ValueError('Li3N endpoints are not admitted')
    out=ROOT/'deployment/Li3N_charged_NEB_P40_v1';out.mkdir(exist_ok=False)
    shutil.copy2(source/'audit.json',out/'audit.json')
    for endpoint in ['initial','final']:
        folder=out/endpoint;folder.mkdir()
        for name in ['CONTCAR','vasprun.xml']:shutil.copy2(source/endpoint/name,folder/name)
    manifest=dict(case='Li3N_VLi_minus1',source_main_Slurm_job='194826',
        source_main_pair_directory='<HPC_ROOT>/sei_inverse_design/results/charged_endpoint_pair_audit_v1/Li3N_VLi_minus1',
        private_PAW='combined/Li_sv_N/POTCAR',metadata=audit['metadata'],
        files={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()},
        intermediate_images=5,precondition_fmax_eV_A=.12,climb_fmax_eV_A=.04,source_pending_hold_required=True,
        scientific_scope='Same audited alpha-Li3N basal vacancy pilot as pending main GPU job',
        production_transport_admitted=False)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2));print('Frozen exact audited Li3N pair for P40 GPU NEB')


if __name__=='__main__':main()
