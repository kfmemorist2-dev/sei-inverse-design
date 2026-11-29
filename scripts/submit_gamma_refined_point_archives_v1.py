"""Attach metadata-only afterany archives to existing GPU tasks; resumable receipts."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, re, subprocess, tempfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    source=json.loads((ROOT/'results/gamma_normal_force_refinement_GPU_submission.json').read_bytes())
    package=ROOT/source['package'];manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    if sha(manifest)!=source['package_manifest_sha256'] or config['normal_refinement_indices']!=source['array_indices']:
        raise ValueError('Existing GPU submission/package identity differs')
    path=ROOT/'results/gamma_refined_point_archive_submissions_v1.json'
    scripts=['archive_gamma_refined_point_v1.py','archive_gamma_refined_point_v1.sbatch']
    script_hashes={n:sha((ROOT/'scripts'/n).read_bytes()) for n in scripts}
    saved=json.loads(path.read_bytes()) if path.exists() else dict(source_array_job=source['Slurm_array_job'],package_manifest_sha256=sha(manifest),scripts_sha256=script_hashes,archives=[],scientific_GPU_tasks_resubmitted=False)
    if saved['source_array_job']!=source['Slurm_array_job'] or saved['package_manifest_sha256']!=sha(manifest) or saved['scripts_sha256']!=script_hashes:
        raise ValueError('Do not overwrite prior submission lineage')
    for name in scripts:
        subprocess.run(['scp',str(ROOT/'scripts'/name),'battery-server:'+REMOTE+'scripts/'+name],check=True)
        with tempfile.TemporaryDirectory() as tmp:
            copy=Path(tmp)/name
            subprocess.run(['scp','battery-server:'+REMOTE+'scripts/'+name,str(copy)],check=True)
            if sha(copy.read_bytes())!=script_hashes[name]:raise ValueError('Small remote script readback differs')
    subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',
                    'bash -n '+REMOTE+'scripts/archive_gamma_refined_point_v1.sbatch'],check=True)
    for index in config['normal_refinement_indices']:
        if any(row['index']==index for row in saved['archives']):continue
        alias=f'{source["Slurm_array_job"]}_{index}'
        command=f'sbatch --parsable --dependency=afterany:{alias} {REMOTE}scripts/archive_gamma_refined_point_v1.sbatch {source["Slurm_array_job"]} {index} {sha(manifest)}'
        value=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',command],text=True).strip()
        if not re.fullmatch(r'[1-9][0-9]*(?:;[A-Za-z0-9_.-]+)?',value):raise ValueError('Unexpected sbatch output; inspect before retry')
        job=int(value.split(';')[0]);saved['archives'].append(dict(index=index,source_alias=alias,archive_job=job,dependency='afterany:'+alias,utc=datetime.now(timezone.utc).isoformat()))
        temporary=path.with_suffix('.tmp');temporary.write_text(json.dumps(saved,indent=2),encoding='utf-8');temporary.replace(path)
        print(json.dumps(dict(index=index,archive_job=job)),flush=True)

if __name__=='__main__':main()
