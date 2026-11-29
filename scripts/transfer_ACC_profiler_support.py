"""Small vendor profiler stream: allocated main node to dedicated host, no local payload."""
from pathlib import Path
import argparse
import json
import shlex
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--source-job',required=True);args=parser.parse_args()
    if not args.source_job.isdecimal():raise ValueError('Explicit allocation ID required')
    main_ssh=['ssh','-o','BatchMode=yes','battery-server']
    state=subprocess.check_output(main_ssh+['squeue -h -j '+args.source_job+' -o %T'],text=True).strip()
    if state!='RUNNING':raise ValueError('Source allocation not running')
    source='/public/software/hpc_sdk/Linux_x86_64/24.5/compilers/lib/libaccprof.so'
    step='srun --jobid='+args.source_job+' --overlap --ntasks=1 --cpus-per-task=1 --mpi=none '
    digest=subprocess.check_output(main_ssh+[step+'sha256sum '+shlex.quote(source)],text=True,timeout=35).split()[0]
    if len(digest)!=64:raise ValueError('Invalid source fingerprint')
    destination='<P40_ROOT>/sei_inverse_design/runtime/ACC_profiling_support_v1'
    host=['ssh','-o','BatchMode=yes','aiuser@<GPU_NODE_P40>']
    out=ROOT/'results/GPU_backend_diagnostics/ACC_profiling_support_P40_v1';out.mkdir(exist_ok=False)
    subprocess.run(host+['umask 077; mkdir '+shlex.quote(destination)],check=True)
    with (out/'source.stderr.txt').open('wb') as source_error,(out/'destination.stderr.txt').open('wb') as destination_error:
        producer=subprocess.Popen(main_ssh+[step+'cat -- '+shlex.quote(source)],stdout=subprocess.PIPE,stderr=source_error)
        consumer=subprocess.Popen(host+['umask 077; cat > '+shlex.quote(destination+'/libaccprof.so.part')],stdin=producer.stdout,stdout=subprocess.DEVNULL,stderr=destination_error)
        producer.stdout.close()
        code=consumer.wait(timeout=45);source_code=producer.wait(timeout=10)
    if code or source_code:raise RuntimeError('Profiler stream failed; preserve partial file for inspection')
    received=subprocess.check_output(host+['sha256sum '+shlex.quote(destination+'/libaccprof.so.part')],text=True).split()[0]
    if received!=digest:raise ValueError('Profiler stream fingerprint differs')
    subprocess.run(host+['test ! -e '+shlex.quote(destination+'/libaccprof.so')+' && mv -- '+shlex.quote(destination+'/libaccprof.so.part')+' '+shlex.quote(destination+'/libaccprof.so')],check=True)
    dependencies=subprocess.check_output(host+['LD_LIBRARY_PATH=<P40_ROOT>/sei_inverse_design/runtime/periodic_DFT_portable_v1/lib ldd '+shlex.quote(destination+'/libaccprof.so')],text=True)
    (out/'dependencies.txt').write_text(dependencies)
    if 'not found' in dependencies:raise RuntimeError('Profiler dependencies unresolved; do not certify execution')
    receipt=dict(source_allocation=args.source_job,source_path=source,destination=destination+'/libaccprof.so',sha256=digest,
        transfer_hash_verified=True,dependency_resolution_passed=True,local_payload_stored=False,cloud_payload_uploaded=False,
        active_VASP_binary_or_runtime_modified=False,Fock_GPU_execution_certified=False,
        next_step='Prepend this separate support directory to LD_LIBRARY_PATH for a new GPU HSE static probe; inspect actual profiler output.')
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))


if __name__=='__main__':main()
