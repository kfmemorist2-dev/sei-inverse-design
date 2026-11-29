"""Six fresh fixed-geometry controls on the audited actual negative-c path."""
from pathlib import Path
import hashlib,json,subprocess
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/dedicated_NEB_raw_audits/20261106T144244Z/Li3N_direct_vertical_NEB_P40_v1_20261105'
    audit=json.loads((source/'audit.json').read_text());winding=json.loads((source/'winding_audit.json').read_text());trajectory=source/'climb.traj'
    digest=hashlib.sha256(trajectory.read_bytes()).hexdigest()
    if digest!=audit['source_climb_trajectory_sha256'] or digest!=winding['source_trajectory_sha256'] or not audit['full_pilot_force_gate_accepted'] or not winding['actual_moving_ion_path_monotone_axial']:
        raise ValueError('Actual raw-audited winding-identified closed path required')
    images=read(trajectory,index='-7:');saddle=max(range(len(images)),key=lambda i:images[i].get_potential_energy())
    if saddle in [0,6]:raise ValueError('Interior maximum required for this frozen-pair control')
    package=ROOT/'deployment/Li3N_direct_vertical_frozen_checks_v1';package.mkdir(exist_ok=False);records=[]
    for name,cut,mesh in [('reference',950,[4,4,3]),('cut1150',1150,[4,4,3]),('kfine',950,[5,5,4])]:
        for label,index in [('initial',0),('saddle',saddle)]:
            folder=package/(name+'_'+label);folder.mkdir()
            write(folder/'POSCAR',images[index],format='vasp',vasp5=True,direct=True)
            Incar(dict(ENCUT=cut,PREC='Accurate',EDIFF=1e-8,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,NELECT=110,
                       ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                       NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(folder/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
            records.append(dict(endpoint=folder.name,folder=folder.name,setting=name,geometry=label,image_index=index,NELECT=110,ENCUT_eV=cut,kmesh=mesh))
    for path in package.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    meta=dict(case=package.name,phase='Li3N',atoms=31,charge_e=-1,NELECT=110,expected_paw_valence={'Li':3,'N':5},
              source_trajectory_sha256=digest,source_raw_audit_sha256=hashlib.sha256((source/'audit.json').read_bytes()).hexdigest(),
              source_winding_audit_sha256=hashlib.sha256((source/'winding_audit.json').read_bytes()).hexdigest(),
              actual_unwrapped_Li_displacement_A=winding['actual_unwrapped_Li_displacement_A'],
              reference_pilot_barrier_eV=audit['forward_barrier_eV'],frozen_difference_target_eV=.001,
              limitation='Frozen actual negative-c direct path initial/maximum; prospective1meV sensitivity target for this0.636eV pilot. Not reoptimized high-setting NEB, network, alpha-phase stability or conductivity.')
    config=dict(metadata=meta,records=records,calculation_kind='static_path_convergence',PAW_source_kind='private_supplement',
                private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=audit['actual_PAW_sha256'],force_acceptance_eV_A=.025,
                production_transport_admitted=False,files={p.relative_to(package).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li3N_direct_vertical_frozen_checks_P40_v1_20261106'
    preflight=subprocess.check_output(['ssh','-o','BatchMode=yes',host,'nvidia-smi --id=0 --query-gpu=index,uuid,temperature.gpu,memory.used,utilization.gpu --format=csv,noheader,nounits; squeue -h'],text=True)
    line=preflight.strip().splitlines()
    if len(line)!=1:raise ValueError('Separate root Slurm queue must be empty before this dedicated launch')
    fields=[s.strip() for s in line[0].split(',')]
    if fields[1]!='GPU-fd55b5c5-5f5e-09ed-417e-2155928233ac' or float(fields[2])>78 or float(fields[3])>256 or float(fields[4])>0:
        raise ValueError('Dedicated GPU0 not idle/healthy at launch preflight')
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_Li3N_direct_vertical_frozen_checks_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
             f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {package.name} --host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    receipt=dict(job=job,GPU=0,source_closed_NEB='Li3N_direct_vertical_NEB_P40_v1_20261105',package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
                 frozen_difference_target_eV=.001,launch_preflight=preflight,observation=observation.stdout,CPU_scientific_fallback=False)
    (ROOT/'results/Li3N_direct_vertical_frozen_checks_submission.json').write_text(json.dumps(receipt,indent=2))
    print('Queued six fresh actual-GPU frozen controls on released P40 GPU0; no new optimized-path claim.')


if __name__=='__main__':main()
