"""Separate cut/k sensitivity checks on the audited LiF vacancy path, actual GPU only."""
from pathlib import Path
import hashlib
import json
import subprocess
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/LiF_NEB_GPU_194815';audit=json.loads((source/'audit.json').read_text())
    if hashlib.sha256((source/'climb.traj').read_bytes()).hexdigest()!=audit['source_climb_trajectory_sha256']:
        raise ValueError('Audited path differs')
    images=read(source/'climb.traj',index='-7:');package=ROOT/'deployment/LiF_frozen_checks_v1'
    package.mkdir(exist_ok=False);records=[]
    settings=[('reference',1050,[3,3,3]),('cut1250',1250,[3,3,3]),('kfine',1050,[4,4,4])]
    for name,cut,mesh in settings:
        for label,index in [('initial',0),('saddle',3)]:
            folder=package/(name+'_'+label);folder.mkdir()
            write(folder/'POSCAR',images[index],format='vasp',vasp5=True,direct=True)
            Incar(dict(ENCUT=cut,PREC='Accurate',EDIFF=1e-8,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,NELECT=268,
                ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(folder/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
            records.append(dict(endpoint=folder.name,folder=folder.name,setting=name,geometry=label,
                image_index=index,NELECT=268,ENCUT_eV=cut,kmesh=mesh))
    for path in package.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=package.name,phase='LiF',atoms=53,charge_e=-1,NELECT=268,
        expected_paw_valence={'Li':3,'F':7},source_trajectory_sha256=audit['source_climb_trajectory_sha256'],
        reference_pilot_barrier_eV=audit['forward_barrier_eV'],frozen_difference_target_eV=.01,
        limitation='Frozen original-pilot initial/saddle; target10meV is specific to the ~0.657eV LiF path. Not a reoptimized strong-setting path or conductivity.')
    config=dict(metadata=metadata,records=records,calculation_kind='static_path_convergence',
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_F/POTCAR',
        force_acceptance_eV_A=.025,production_transport_admitted=False,
        files={str(p.relative_to(package)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    host='compute@<GPU_NODE_V100>';remote='<V100_ROOT>/sei_inverse_design'
    options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp',*options,'-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_LiF_frozen_checks_v1.py'
    subprocess.run(['scp',*options,str(worker),host+':'+alias],check=True)
    job='LiF_frozen_checks_V100_v1_20261106'
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/v100_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} '
        f'--package {package.name} --host-kind v100 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh',*options,host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/LiF_frozen_checks_submission.json').write_text(json.dumps(dict(job=job,GPU=1,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        waits_for_Ag_halfstep_and_Li3N_frozen_checks_GPU_lock=True,CPU_fallback=False,observation=observation.stdout),indent=2))
    print('Queued six actual-GPU LiF frozen calls, separate cutoff/k checks with 10meV barrier-sensitivity target')


if __name__=='__main__':main()
