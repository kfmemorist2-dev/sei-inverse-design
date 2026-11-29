"""Preserve closed convergence stages and move only the failed dense-k static to P40."""
from pathlib import Path
import hashlib
import io
import json
import subprocess
import tempfile
import zipfile
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result
from periodic_DFT_contract import compare_static

ROOT=Path(__file__).resolve().parents[1]
SOURCE='periodic_DFT_elastic_LiF050_reg0_V100_v1_20261105'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    catalog=ROOT/'results/dedicated_checkpoints/20261105T145612Z/manifest.json'
    record=next(r for r in json.loads(catalog.read_text())['checkpoints'] if r['job']==SOURCE)
    archive=catalog.parent/record['local_file']
    if sha(archive)!=record['sha256']:raise ValueError('Source checkpoint differs')
    package=ROOT/'deployment/periodic_kfine_P40_v1';package.mkdir(exist_ok=False)
    closed=[]
    with zipfile.ZipFile(archive) as z:
        prefix='queue/'+SOURCE+'/'
        state=json.loads(z.read(prefix+'status.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
        config=provenance['package'];reports=json.loads(z.read(prefix+'partial_result.json'))['results']
        if state['stage']!='failed_requires_review' or '139 in kfine1250' not in state['error']:raise ValueError('Expected exact terminal dense-k failure')
        for name in ['reference1250','cut1450']:
            row=next(r for r in reports if r['name']==name)
            with zipfile.ZipFile(io.BytesIO(z.read(prefix+name+'_raw.zip'))) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp);payload=raw.read('vasprun.xml');(folder/'vasprun.xml').write_bytes(payload)
                if hashlib.sha256(payload).hexdigest()!=row['XML_sha256']:raise ValueError('Closed XML differs')
                actual=charge_and_result(folder)
                if actual['NELECT']!=232 or actual['charge_e']!=0:raise ValueError('Wrong neutral quantum state')
                if abs(actual['energy_eV']-row['energy_eV'])>1e-7 or not np.allclose(actual['forces_eV_A'],row['forces_eV_A'],atol=1e-8,rtol=0):raise ValueError('Closed force/energy report differs')
                if not np.allclose(actual['stress_VASP_kbar']*.1,row['stress_VASP_compressive_GPa'],atol=1e-8,rtol=0):raise ValueError('Closed stress report differs')
                if raw.read('POSCAR')!=(ROOT/'deployment/periodic_DFT_elastic_LiF050_reg0_v1/POSCAR').read_bytes():raise ValueError('Convergence geometry differs')
            closed.append(row)
        comparison=compare_static(closed[0],closed[1],config['thresholds'])
        folder=package/'kfine1250';folder.mkdir()
        with zipfile.ZipFile(io.BytesIO(z.read(prefix+'kfine1250_raw.zip'))) as raw:
            for name in ['INCAR','KPOINTS','POSCAR']:(folder/name).write_bytes(raw.read(name))
        samples=json.loads(z.read(prefix+'kfine1250_GPU_use.json'))
        peak=max(float(r['sample'].split(',')[1]) for r in samples)
    report=dict(source_checkpoint=record,closed_cutoff_comparison=comparison,failed_dense_k_exit_code=139,
        failed_dense_k_peak_memory_MiB=peak,failure_cause='GPU allocation-path crash near 16GB capacity; memory pressure suspected, not a proven sole cause.',
        completed_reference_or_cutoff_restarted=False,source_PAW_sha256=provenance['PAW_sha256'],
        native_elasticity_admitted=False,next_step='Retry only identical dense-k inputs on a certified 24GB P40 GPU; compare to preserved reference before any relaxation/Cij admission.')
    out=ROOT/'results/periodic_DFT_cutoff_audit_v1';out.mkdir(exist_ok=False);(out/'analysis.json').write_text(json.dumps(report,indent=2))
    manifest=dict(metadata=dict(case=package.name,phase='LiF_Li2S_periodic',atoms=50,charge_e=0,NELECT=232,
        expected_paw_valence={'Li':3,'S':6,'F':7},scope='Dense-k convergence recovery only; no new independent geometry or Cij'),
        records=[dict(endpoint='kfine1250',folder='kfine1250',NELECT=232)],calculation_kind='static_path_convergence',
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_S_F/POTCAR',
        force_acceptance_eV_A=.005,production_transport_admitted=False,source_recovery=report,
        files={str(p.relative_to(package)).replace('\\','/'):sha(p) for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(manifest,indent=2))
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='periodic_kfine_P40_v1_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_periodic_kfine_P40_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {package.name} '
        f'--host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/periodic_kfine_P40_submission.json').write_text(json.dumps(dict(job=job,GPU=0,report=report,
        package_manifest_sha256=sha(package/'manifest.json'),observation=result.stdout),indent=2))
    print(json.dumps(dict(job=job,cutoff_comparison=comparison,failed_V100_peak_MiB=peak)))


if __name__=='__main__':main()
