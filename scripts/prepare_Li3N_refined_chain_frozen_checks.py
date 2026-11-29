"""Sub-meV sensitivity of the completed small-barrier pilot, actual GPU only."""
from pathlib import Path
import hashlib
import json
import subprocess
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/Li3N_refined_endpoint_chain_v1';audit=json.loads((source/'analysis.json').read_text())
    if not audit['full_chain_force_0p005_gate_accepted']:raise ValueError('Full refined-endpoint chain force gate not accepted')
    if hashlib.sha256((source/'verified_chain.traj').read_bytes()).hexdigest()!=audit['verified_chain_sha256']:
        raise ValueError('Audited path differs')
    images=read(source/'verified_chain.traj',index='-7:');package=ROOT/'deployment/Li3N_refined_chain_frozen_checks_v2'
    package.mkdir(exist_ok=False);records=[]
    settings=[('reference',950,[4,4,3]),('cut1150',1150,[4,4,3]),('kfine',950,[5,5,4])]
    for name,cut,mesh in settings:
        for label,index in [('initial',0),('saddle',3)]:
            folder=package/(name+'_'+label);folder.mkdir()
            write(folder/'POSCAR',images[index],format='vasp',vasp5=True,direct=True)
            Incar(dict(ENCUT=cut,PREC='Accurate',EDIFF=1e-8,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,NELECT=110,
                ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(folder/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
            records.append(dict(endpoint=folder.name,folder=folder.name,setting=name,geometry=label,
                image_index=index,NELECT=110,ENCUT_eV=cut,kmesh=mesh))
    for path in package.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=package.name,phase='Li3N',atoms=31,charge_e=-1,NELECT=110,
        expected_paw_valence={'Li':3,'N':5},source_trajectory_sha256=audit['verified_chain_sha256'],
        reference_pilot_barrier_eV=audit['forward_barrier_eV'],frozen_difference_target_eV=.0005,
        limitation='Frozen force-verified refined-endpoint chain initial/saddle; neither a reoptimized strong-setting path nor conductivity. Old coarse-geometry controls remain a separate task.')
    config=dict(metadata=metadata,records=records,calculation_kind='static_path_convergence',
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',
        force_acceptance_eV_A=.025,production_transport_admitted=False,
        files={str(p.relative_to(package)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    host='compute@<GPU_NODE_V100>';remote='<V100_ROOT>/sei_inverse_design'
    options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp',*options,'-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_Li3N_refined_chain_frozen_checks_v2.py'
    subprocess.run(['scp',*options,str(worker),host+':'+alias],check=True)
    job='Li3N_refined_chain_frozen_checks_V100_v2_20261106'
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/v100_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} '
        f'--package {package.name} --host-kind v100 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh',*options,host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/Li3N_refined_chain_frozen_checks_submission.json').write_text(json.dumps(dict(job=job,GPU=0,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        waits_for_direct_vertical_endpoints_GPU_lock=True,CPU_fallback=False,observation=observation.stdout),indent=2))
    print('Queued six actual-GPU refined-chain frozen calls with 0.5meV target on GPU0; coarse controls kept separate')


if __name__=='__main__':main()
