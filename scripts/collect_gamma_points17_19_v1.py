"""Collect three closed Slurm raw points and independently verify derivatives."""
from pathlib import Path
import hashlib,json,subprocess,tempfile,zipfile
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result
ROOT=Path(__file__).resolve().parents[1]
REMOTE='battery-server:<HPC_ROOT>/sei_inverse_design/'


def main():
    out=ROOT/'results/interim_closed_strain_audits/gamma_phosphate_finite_strain_GPU_v1/job_195100'
    out.mkdir(parents=True,exist_ok=False)
    subprocess.run(['scp',REMOTE+'campaigns/gamma_phosphate_finite_strain_GPU_v1/analysis/job_195100/report.json',str(out/'report.json')],check=True)
    report=json.loads((out/'report.json').read_bytes());validated=[]
    for archive_job,index,source_job in [(195104,17,195068),(195105,18,195071),(195106,19,195072)]:
        receipt_path=out/f'collection_receipt_point{index}.json'
        subprocess.run(['scp',REMOTE+f'bundles/point_checks/archive_{archive_job}.json',str(receipt_path)],check=True)
        receipt=json.loads(receipt_path.read_bytes())
        if receipt['index']!=index or receipt['source_job']!=source_job or receipt['case']!=report['case'] or receipt['licensed_payload_included']:
            raise ValueError('Actual archived point identity differs')
        archive=out/Path(receipt['archive']).name
        if not receipt['archive'].startswith('<HPC_ROOT>/sei_inverse_design/bundles/point_checks/'):
            raise ValueError('Unexpected remote artifact')
        subprocess.run(['scp','battery-server:'+receipt['archive'],str(archive)],check=True)
        if archive.stat().st_size!=receipt['bytes'] or hashlib.sha256(archive.read_bytes()).hexdigest()!=receipt['sha256']:
            raise ValueError('Archive transfer differs')
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
            prefix=receipt['source_work']+'/relax/'
            row=next(r for r in report['actual_raw_samples'] if r['index']==index)
            binding=next(r for r in report['raw_provenance'] if r['index']==index)
            for name in ['vasprun.xml','CONTCAR','INCAR','KPOINTS']:
                data=z.read(prefix+name);(Path(tmp)/name).write_bytes(data)
                if name in ['vasprun.xml','CONTCAR'] and hashlib.sha256(data).hexdigest()!=binding['XML_sha256' if name=='vasprun.xml' else 'CONTCAR_sha256']:
                    raise ValueError('Slurm report/raw binding differs')
            q=charge_and_result(Path(tmp));force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if q['charge_e']!=0 or q['NELECT']!=152 or len(q['forces_eV_A'])!=32:
                raise ValueError('Actual neutral gamma model differs')
            if force>.005 or abs(force-row['max_force_eV_A'])>1e-7 or not np.allclose(-q['stress_VASP_kbar']*.1,row['Cauchy_tensile_GPa'],atol=1e-7,rtol=0):
                raise ValueError('Actual derivatives/force gate differ')
            validated.append(dict(index=index,source_job=source_job,max_force_eV_A=force,actual_raw_XML_SCF_and_derivatives_verified=True))
        receipt.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
        receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    result=dict(new_points=validated,closed_points=len(report['actual_raw_samples']),missing=report['missing_points'],
                full_tensor_admitted=False,source_report=(out/'report.json').relative_to(ROOT).as_posix())
    (out/'local_validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))


if __name__=='__main__':main()
