"""Infrastructure checkpoint: completed calls and atomic metadata, no licensed inputs/cache."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import zipfile


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--job',required=True);args=p.parse_args()
    root=args.project.resolve();out=root/'queue'/args.job;state=json.loads((out/'status.json').read_text())
    selected=[p for p in out.iterdir() if p.is_file() and p.suffix in ['.json','.jsonl','.csv','.txt','.py']]
    selected.extend(p for p in out.glob('*_raw.zip') if zipfile.is_zipfile(p))
    work=Path(state.get('work',str(root/'campaigns/dedicated_charged_endpoints_v1'/args.job)))
    if work.resolve()!=root and root not in work.resolve().parents:raise ValueError('Scientific source escapes project')
    if work.exists():
        selected.extend(p for p in work.glob('image*/call_*.zip') if zipfile.is_zipfile(p))
        selected.extend(p for p in work.glob('image*/call_*.json'))
        if (work/'initial_images.traj').exists():selected.append(work/'initial_images.traj')
        if state['stage'] in ['CI_NEB','CI_NEB_complete','CI_NEB_needs_continuation'] and 'precondition_converged' in state:
            selected.extend(work/name for name in ['precondition.traj','precondition.log'] if (work/name).is_file())
        if state['stage'] in ['CI_NEB_complete','CI_NEB_needs_continuation']:
            selected.extend(p for p in work.iterdir() if p.suffix in ['.traj','.log'])
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    archive=root/'queue'/(args.job+'_checkpoint_'+stamp+'.zip')
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(root))
    report=dict(job=args.job,created_utc=stamp,archive=str(archive),bytes=archive.stat().st_size,
        sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected)),
        current_observed_state=state,scope='Completed scientific force calls, atomic metadata and closed precondition trajectory after CI stage starts; active trajectories/cache stay on host',
        licensed_PAW_or_binaries_included=False)
    descriptor=archive.with_suffix('.json');descriptor.write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
