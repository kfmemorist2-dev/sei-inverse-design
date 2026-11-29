"""Collect explicit Slurm strain artifacts, binding actual inputs and derivatives."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,re,subprocess,tempfile,zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path(__file__).resolve().parents[1]
REMOTE='battery-server:<HPC_ROOT>/sei_inverse_design/'


def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',required=True,choices=['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1'])
    p.add_argument('--analysis-job',required=True,type=int)
    p.add_argument('--point',required=True,action='append',help='point:actual_numeric_source_job:archive_job')
    args=p.parse_args();specs=[]
    for value in args.point:
        if not re.fullmatch(r'[0-9]+:[0-9]+:[0-9]+',value):raise ValueError('Three explicit decimal identities required; array aliases are not numeric source jobs')
        spec=tuple(map(int,value.split(':')))
        if not 0<=spec[0]<24 or min(spec[1:])<=0:raise ValueError('Invalid point/job identity')
        specs.append(spec)
    if args.analysis_job<=0 or len({s[0] for s in specs})!=len(specs):raise ValueError('Positive analysis identity and unique requested points required')
    package=ROOT/'deployment'/args.case;manifest_bytes=(package/'manifest.json').read_bytes();config=json.loads(manifest_bytes)
    out=ROOT/'results/interim_closed_strain_audits'/args.case/('job_'+str(args.analysis_job));out.mkdir(parents=True,exist_ok=False)
    subprocess.run(['scp',REMOTE+f'campaigns/{args.case}/analysis/job_{args.analysis_job}/report.json',str(out/'report.json')],check=True)
    report=json.loads((out/'report.json').read_bytes());validated=[]
    if report['case']!=args.case or report['package_manifest_sha256']!=sha(manifest_bytes):raise ValueError('Analysis source/frozen package identity differs')
    for index,source_job,archive_job in specs:
        receipt_path=out/f'collection_receipt_point{index}.json'
        subprocess.run(['scp',REMOTE+f'bundles/point_checks/archive_{archive_job}.json',str(receipt_path)],check=True)
        receipt=json.loads(receipt_path.read_bytes());expected_work=f'campaigns/{args.case}/point_{index:02d}/job_{source_job}'
        if receipt['index']!=index or receipt['source_job']!=source_job or receipt['case']!=args.case or receipt['source_work']!=expected_work or receipt['licensed_payload_included']:
            raise ValueError('Archived point identity differs')
        if not receipt['archive'].startswith('<HPC_ROOT>/sei_inverse_design/bundles/point_checks/'):
            raise ValueError('Unexpected remote archive path')
        archive=out/Path(receipt['archive']).name
        subprocess.run(['scp','battery-server:'+receipt['archive'],str(archive)],check=True)
        if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Transfer length/SHA differs')
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
            if any(Path(n).name in ['POTCAR','WAVECAR','CHGCAR'] for n in z.namelist()):raise ValueError('Unexpected licensed/cache payload')
            prefix=expected_work+'/relax/';leaf=Path(tmp)
            point=next(r for r in config['points'] if r['index']==index)
            row=next(r for r in report['actual_raw_samples'] if r['index']==index)
            binding=next(r for r in report['raw_provenance'] if r['index']==index)
            for name in ['vasprun.xml','CONTCAR','POSCAR','INCAR','KPOINTS']:
                data=z.read(prefix+name);(leaf/name).write_bytes(data)
                expected=(binding['XML_sha256' if name=='vasprun.xml' else 'CONTCAR_sha256'] if name in ['vasprun.xml','CONTCAR'] else config['files'][point['POSCAR_file'] if name=='POSCAR' else name])
                if sha(data)!=expected:raise ValueError('Actual input/output binding differs: '+name)
            require_normal_gpu_termination(z.read(prefix+'OUTCAR'),z.read(prefix+'vasp.stdout'))
            initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');final=read(leaf/'CONTCAR',format='vasp')
            counts=Counter(initial.get_chemical_symbols());valences={'Li':3,'P':5,'O':6,'C':4};expected_paw=[]
            for item in config['expected_PAW_metadata']:
                element='Li' if item['species']=='Li_sv' else item['species']
                expected_paw.append(dict(atomspertype=counts[element],element=element,valence=valences[element],pseudopotential=item['titel']))
            signature=require_same_paw((leaf/'vasprun.xml').read_bytes(),expected_paw)
            q=charge_and_result(leaf);force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if q['charge_e']!=0 or q['NELECT']!=config['NELECT'] or len(actual)!=config['atoms'] or actual.get_chemical_symbols()!=initial.get_chemical_symbols():raise ValueError('Actual neutral model differs')
            for atoms in [actual,final]:
                if not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or atoms.get_chemical_symbols()!=initial.get_chemical_symbols():raise ValueError('Fixed strain cell/order changed')
            _,distance=find_mic(final.positions-actual.positions,actual.cell,pbc=True)
            if max(distance)>1e-6:raise ValueError('Actual final geometry differs from XML')
            if not np.isfinite(force) or force>config['force_limit_eV_A'] or abs(force-row['max_force_eV_A'])>1e-7 or not np.allclose(-q['stress_VASP_kbar']*.1,row['Cauchy_tensile_GPa'],atol=1e-7,rtol=0):raise ValueError('Actual derivatives/force gate differ')
            validated.append(dict(index=index,source_job=source_job,max_force_eV_A=force,actual_raw_XML_SCF_and_derivatives_verified=True,normal_GPU_termination_verified=True,actual_XML_PAW_signature=signature))
        receipt.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
        receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    result=dict(new_points=validated,closed_points=len(report['actual_raw_samples']),missing=report['missing_points'],full_tensor_accepted_in_Slurm_report=report['accepted'],source_report=(out/'report.json').relative_to(ROOT).as_posix(),analyzer_sha256=sha(Path(__file__).read_bytes()))
    (out/'local_validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))


if __name__=='__main__':main()
