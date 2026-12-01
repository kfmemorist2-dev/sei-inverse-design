"""Slurm-only targeted archive of one closed remaining-transport endpoint."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import os
import zipfile

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def main():
    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Allocated archive node required')
    parser = argparse.ArgumentParser()
    parser.add_argument('case')
    parser.add_argument('endpoint', choices=['initial', 'final'])
    parser.add_argument('source_job', type=int)
    args = parser.parse_args()
    config = json.loads((ROOT/'campaigns/remaining_transport_classes_v1/manifest.json').read_text())
    metadata = next(r for r in config['cases'] if r['case'] == args.case)
    if args.source_job < 1:
        raise ValueError('Positive source job required')
    work = ROOT/'campaigns/remaining_transport_classes_v1'/args.case/args.endpoint/f'job_{args.source_job}'
    state = json.loads((work/'status.json').read_text())
    result = json.loads((work/'result.json').read_text())
    if not (work/'completed.json').exists() or state['stage'] != 'complete_requires_vacancy_identity_audit' or state['source_record'] != metadata:
        raise ValueError('Actually closed matching endpoint required')
    if hashlib.sha256((work/'vasprun.xml').read_bytes()).hexdigest() != result['XML_sha256']:
        raise ValueError('Closed XML/report binding differs')
    names = ['INCAR','POSCAR','KPOINTS','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout',
             'completed.json','result.json','status.json','GPU_backend.json','paw_metadata.json','input_text_encoding.json']
    selected = [work/name for name in names]
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    dest = ROOT/'bundles/endpoint_checks'
    dest.mkdir(parents=True, exist_ok=True)
    archive = dest/f'{args.case}_{args.endpoint}_source{args.source_job}_{stamp}.zip'
    with zipfile.ZipFile(archive, 'x', zipfile.ZIP_DEFLATED) as z:
        for path in selected:
            z.write(path, path.relative_to(ROOT))
    record = dict(phase=args.case+'_'+args.endpoint,kind='remaining_transport_GPU_endpoint',
                  file=archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(selected))
    report = dict(archive=str(archive),record=record,archive_job=os.environ['SLURM_JOB_ID'],
                  source_job=args.source_job,licensed_payload_included=False,vacancy_identity_audited=False)
    (dest/f"archive_{os.environ['SLURM_JOB_ID']}.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report))


if __name__ == '__main__':
    main()
