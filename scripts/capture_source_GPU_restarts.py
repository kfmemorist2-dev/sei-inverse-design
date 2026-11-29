"""Slurm metadata-only recovery capture; never stop jobs or run MD steps."""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import zipfile
from inspect_source_GPU_restart_state import ROOT, SOURCE, main as inspect


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def copy_stable(source, destination):
    before = source.stat()
    payload = source.read_bytes()
    middle = source.stat()
    digest = hashlib.sha256(payload).hexdigest()
    if (before.st_size, before.st_mtime_ns) != (middle.st_size, middle.st_mtime_ns):
        raise RuntimeError('Source changed during capture: ' + str(source))
    if sha(source) != digest:
        raise RuntimeError('Source readback changed: ' + str(source))
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(payload)
    if sha(destination) != digest:
        raise RuntimeError('Copy verification failed')
    return dict(source=str(source), copy=str(destination), bytes=len(payload), sha256=digest)


def main():
    if not os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('Slurm metadata allocation required')
    inspect()
    folder = ROOT/'campaigns/resource_restart_inspection_v1'/('job_'+os.environ['SLURM_JOB_ID'])
    report = json.loads((folder/'inspection.json').read_text())
    captures = []
    for job in report['jobs']:
        if job['state'] != 'RUNNING' or job['claims_found'] != 1:
            raise RuntimeError('Require one identified live case per source worker')
        case = job['cases'][0]
        if len(case['periodic_restart_candidates']) < 3:
            raise RuntimeError('Need at least two closed periodic restarts')
        dest = folder/job['requested_job']
        files = []
        # The newest is deliberately excluded: a later sequential file proves
        # each selected filename has already completed its write operation.
        for row in case['periodic_restart_candidates'][:-1]:
            source = Path(row['file'])
            files.append(copy_stable(source, dest/source.name))
        run = Path(case['run_directory'])
        for source in [Path(case['claim']), run/'in.lammps', run.parent/'progress.json']:
            files.append(copy_stable(source, dest/source.name))
        selected = dest/Path(case['periodic_restart_candidates'][-2]['file']).name
        # Binary-header / topology readback only: no force evaluation, run 0,
        # integration, minimization, or scientific CPU fallback is performed.
        command = ['/public/software/lammps-22Jul2025/bin/lmp',
                   '-restart2info', str(selected), '-log', 'none']
        try:
            result = subprocess.run(command, cwd=dest, capture_output=True,
                                    text=True, timeout=45)
            output = result.stdout + '\nSTDERR:\n' + result.stderr
            returncode = result.returncode
        except subprocess.TimeoutExpired as exc:
            output = 'Metadata readback timed out; source scientific job untouched.'
            returncode = None
        (dest/'binary_metadata_readback.txt').write_text(output)
        # A successful process alone is insufficient: require explicit atom
        # and restart reading evidence before accepting this metadata check.
        accepted = returncode == 0 and '204 atoms' in output and 'restart' in output.lower()
        captures.append(dict(job=job, case=case, files=files,
            selected_restart=str(selected), metadata_command=command,
            metadata_returncode=returncode, metadata_readback_accepted=accepted,
            exact_GPU_resume_validated=False))
    for name in ['protocols.json', 'frozen.json', 'tasks.json', 'engine_gate.json']:
        copy_stable(SOURCE/'08_results/source_pulse_exploratory_20261030'/name, folder/'source_context'/name)
    for name in ['source_pulse_explore.py', 'pipeline.py']:
        path=SOURCE/'07_analysis'/name
        if path.exists():copy_stable(path,folder/'source_context'/name)
    engine=SOURCE/'runtime/gpu2025_cuda124/lmp'
    # Hash is retained without copying engine/forcefield binaries off-server.
    report.update(captures=captures, GPU_engine=dict(path=str(engine),sha256=sha(engine)),
        ready_for_review=all(c['metadata_readback_accepted'] for c in captures),
        no_jobs_stopped=True, no_source_files_modified=True,
        recovery_boundary='Binary readback is not a trajectory-continuity certificate. Keep claims and interrupted folders; restore on the same GPU engine, preserving fix IDs and the global step clock. Do not blindly release held workers.')
    (folder/'recovery_capture.json').write_text(json.dumps(report,indent=2))
    archive=folder/'recovery_capture.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for path in folder.rglob('*'):
            if path.is_file() and path != archive:z.write(path,path.relative_to(folder))
    (folder/'archive_sha256.txt').write_text(sha(archive)+'\n')
    print(json.dumps(dict(folder=str(folder),ready_for_review=report['ready_for_review'],
        jobs=[dict(job=c['job']['requested_job'],metadata_readback=c['metadata_readback_accepted'],
                   returncode=c['metadata_returncode']) for c in captures])))


if __name__ == '__main__':main()
