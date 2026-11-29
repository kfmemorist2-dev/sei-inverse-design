"""Independent local verification of the four metadata-only restart readbacks."""
from pathlib import Path
import hashlib
import json
import re
import zipfile

ROOT=Path(__file__).resolve().parents[1]


def main():
    folder=ROOT/'results/resource_restart_capture_v1'
    path=folder/'job_194849.zip'
    expected='f27d4d80eed93f7c06b238145e2cc8f991e82a3a51846c8492bdca2a3d6f1f92'
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:raise ValueError('Transfer fingerprint differs')
    records=[]
    with zipfile.ZipFile(path) as z:
        report=json.loads(z.read('recovery_capture.json'))
        frozen=json.loads(z.read('source_context/frozen.json'))
        if report['GPU_engine']['sha256']!=frozen['engine_sha256']:raise ValueError('Source GPU engine differs from its frozen contract')
        for capture in report['captures']:
            job=capture['job']['requested_job']
            text=z.read(job+'/binary_metadata_readback.txt').decode()
            step=int(Path(capture['selected_restart']).name.split('.')[-1])
            actual=int(re.search(r'Current timestep number = (\d+)',text)[1])
            if actual!=step or 'Current timestep size = 0.05' not in text or '204 atoms' not in text:
                raise ValueError('Actual metadata readback differs from restart contract')
            for item in capture['files']:
                payload=z.read(job+'/'+Path(item['copy']).name)
                if hashlib.sha256(payload).hexdigest()!=item['sha256']:raise ValueError('Archived recovery file differs')
            records.append(dict(job=job,step=step,metadata_timestep_verified=True))
    result=dict(archive=path.name,archive_sha256=expected,engine_matches_frozen=True,jobs=records,
        exact_GPU_resume_validated=False)
    (folder/'independent_metadata_audit.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result))


if __name__=='__main__':main()
