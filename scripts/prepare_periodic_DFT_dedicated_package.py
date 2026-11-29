"""Exact public input copies for a non-duplicating migration of pending queries."""
from pathlib import Path
import hashlib
import json
import shutil

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'campaigns/periodic_neutral_DFT_query_v1'
    manifest=json.loads((source/'manifest.json').read_text())
    out=ROOT/'deployment/periodic_neutral_DFT_dedicated_v1';out.mkdir(exist_ok=False)
    records=[]
    for index,row in enumerate(manifest['cases']):
        case=row['case'];folder=out/case;folder.mkdir()
        for filename in ['POSCAR','INCAR','KPOINTS']:shutil.copy2(source/case/filename,folder/filename)
        if hashlib.sha256((folder/'POSCAR').read_bytes()).hexdigest()!=row['POSCAR_sha256']:raise ValueError('Frozen query changed')
        records.append(dict(endpoint=case,folder=case,NELECT=row['NELECT'],source_Slurm_array='194820_'+str(index),
            source_record=row,source_input_sha256={f:hashlib.sha256((source/case/f).read_bytes()).hexdigest() for f in ['POSCAR','INCAR','KPOINTS']}))
    config=dict(metadata=dict(case=out.name,phase='LiF_Li2S_periodic',charge_e=0,expected_paw_valence={'Li':3,'S':6,'F':7}),
        records=records,PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_S_F/POTCAR',
        files={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()},
        calculation_kind='static_periodic_model_validation',force_acceptance_eV_A=.025,
        source_array_must_be_held_and_pending_before_launch=True,production_transport_admitted=False,
        independent_relaxed_DFT_minimum=False,independent_elastic_tensor=False,training_admitted=False)
    (out/'manifest.json').write_text(json.dumps(config,indent=2));print('Exact periodic query input package prepared:',len(records),'cases')


if __name__=='__main__':main()
