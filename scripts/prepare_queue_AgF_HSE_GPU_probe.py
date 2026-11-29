"""Exact existing CPU HSE references for an experimental GPU static parity lane."""
from pathlib import Path
import hashlib
import json
import subprocess
import zipfile
from pymatgen.io.vasp import Incar

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    out=ROOT/'deployment/AgF_HSE_static_GPU_probe_v1';out.mkdir(exist_ok=False);records=[]
    for case in ['AgF_k4_c950','AgF_k6_c950','AgF_k6_c1050']:
        record=next(r for r in catalog['archives'] if r.get('kind')=='independent_hybrid_electronic_check' and r['phase']==case)
        archive=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('HSE CPU reference archive differs')
        folder=out/case;folder.mkdir();prefix='campaigns/electronic_hybrid_v1/'+case+'/'
        with zipfile.ZipFile(archive) as z:
            reference=json.loads(z.read(prefix+'result.json'))
            incar=Incar.from_str(z.read(prefix+'INCAR').decode())
            for name in ['POSCAR','KPOINTS']:(folder/name).write_bytes(z.read(prefix+name))
            for name in ['vasprun.xml','OUTCAR']:(folder/('reference_CPU_'+name)).write_bytes(z.read(prefix+name))
        if not incar.get('LHFCALC') or float(incar['AEXX'])!=.25 or float(incar['HFSCREEN'])!=.2 or incar['ISPIN']!=1:
            raise ValueError('Not the existing scalar HSE06 reference')
        incar.update(NCORE=1,NPAR=1,KPAR=1,NELECT=18);incar.write_file(folder/'INCAR')
        records.append(dict(endpoint=case,folder=case,NELECT=18,reference_CPU_result=reference,
            source_archive=record,source_CPU_XML_sha256=hashlib.sha256((folder/'reference_CPU_vasprun.xml').read_bytes()).hexdigest()))
    for p in out.rglob('*'):
        if p.is_file() and not p.name.startswith('reference_CPU_'):p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    paw=json.loads((ROOT/'results/server_snapshots/AgF/paw_metadata.json').read_text())
    config=dict(metadata=dict(case=out.name,phase='AgF',atoms=2,charge_e=0,NELECT=18,
        expected_paw_valence={'Ag':11,'F':7},functional='HSE06',
        PBE_training_admitted=False,PBE_reaction_energy_admitted=False,
        scope='Static symmetric AgF energy/stress/band probes only; nontrivial forces and native HSE not certified'),
        records=records,calculation_kind='experimental_HSE_static_backend_probe',enable_ACC_profiling=True,
        PAW_source_kind='private_supplement_components',private_PAW_components=[dict(file='potpaw_PBE/'+r['species']+'/POTCAR',sha256=r['sha256']) for r in paw],
        force_acceptance_eV_A=.025,production_transport_admitted=False,
        acceptance_thresholds=dict(energy_eV_atom=.0001,force_eV_A=.001,stress_GPa=.01,sampled_gap_eV=.001),
        nontrivial_force_validation=False,native_HSE_workflow_certified=False,
        requires_Fock_specific_GPU_execution_evidence=True,
        method_sources=['https://vasp.at/wiki/OpenACC_GPU_port_of_VASP','https://vasp.at/wiki/LHFCALC'],
        files={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    host='aiuser@<GPU_NODE_P40>';root='<P40_ROOT>/sei_inverse_design'
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';alias=root+'/scripts/queue_AgF_HSE_static_probe_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(out),host+':'+root+'/deployment/'],check=True)
    subprocess.run(['scp','-o','BatchMode=yes',str(worker),host+':'+alias],check=True)
    job='AgF_HSE_static_probe_P40_v1_20261105'
    command=(f'cd {root} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {root} --job {job} --package {out.name} '
        f'--host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/AgF_HSE_GPU_probe_submission.json').write_text(json.dumps(dict(job=job,GPU=0,
        package_manifest_sha256=hashlib.sha256((out/'manifest.json').read_bytes()).hexdigest(),
        experimental_probe_not_HSE_certification=True,CPU_fallback=False,observation=observation.stdout),indent=2))
    print('Queued three exact existing HSE static probes; no HSE force/native admission')


if __name__=='__main__':main()
