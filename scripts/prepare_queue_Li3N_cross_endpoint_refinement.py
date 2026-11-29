"""Resolve an endpoint-maximum NEB by tightening its actual endpoint minima.

The old finite sampled span is retained; no zero activation energy is admitted.
Vacancy identity after unrestricted refinement must be checked independently.
"""
from pathlib import Path
import json,hashlib,subprocess
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pointer=json.loads((ROOT/'results/Li3N_cross_orbit_complete_raw_audit_latest_stdout.json').read_text());raw_audit=ROOT/pointer['output']/'audit.json';a=json.loads(raw_audit.read_text())
    if not a['full_pilot_force_gate_accepted'] or int(np.argmax(a['energies_eV']))!=0:raise ValueError('This refinement addresses an actual endpoint-maximum chain')
    source=ROOT/'deployment/Li3N_cross_orbit_NEB_P40_v1';manifest=json.loads((source/'manifest.json').read_text());meta=manifest['metadata']
    if sha(source/'manifest.json')!=a['package_manifest_sha256']:raise ValueError('Original endpoint source differs')
    out=ROOT/'deployment/Li3N_cross_endpoint_refinement_v1';out.mkdir(exist_ok=False);records=[]
    for label in ['initial','final']:
        for name in ['CONTCAR','vasprun.xml']:
            if sha(source/label/name)!=manifest['files'][label+'/'+name]:raise ValueError('Actual old endpoint geometry changed')
        atoms=read(source/label/'vasprun.xml',format='vasp-xml');leaf=out/label;leaf.mkdir();write(leaf/'POSCAR',atoms,format='vasp',direct=True,sort=False)
        if len(atoms)!=31:raise ValueError('Wrong actual endpoint')
        incar=Incar.from_str('\n'.join(node.attrib['name']+' = '+node.text.strip() for node in __import__('xml.etree.ElementTree',fromlist=['']).parse(source/label/'vasprun.xml').getroot().find('incar') if node.text))
        incar.update(IBRION=2,ISIF=2,ISYM=0,NSW=400,EDIFF=1e-9,EDIFFG=-.0003,POTIM=.15,NELECT=110,ENCUT=950,NELM=240,NCORE=1,NPAR=1,KPAR=1,LWAVE=False,LCHARG=False)
        incar.write_file(leaf/'INCAR');Kpoints.gamma_automatic([4,4,3]).write_file(leaf/'KPOINTS')
        records.append(dict(endpoint=label,folder=label,NELECT=110,old_actual_XML_sha256=sha(source/label/'vasprun.xml')))
    pristine=ROOT/'deployment/Li3N_cross_orbit_endpoints_v1/perfect_reference_POSCAR'
    (out/'perfect_reference_POSCAR').write_bytes(pristine.read_bytes())
    metadata=dict(meta,case=out.name,source_complete_NEB_audit=raw_audit.relative_to(ROOT).as_posix(),source_complete_NEB_audit_sha256=sha(raw_audit),
                  old_sampled_forward_energy_span_eV=a['forward_barrier_eV'],old_sampled_reverse_energy_span_eV=a['reverse_barrier_eV'],
                  source_highest_energy_is_initial_endpoint=True,source_endpoint_forces_eV_A=a['endpoint_max_forces_eV_A'],
                  stable_endpoint_minima_proven=False,barrierless_transport_proven=False,full_Hessian_verified=False,
                  scope='Unrestricted fixed-cell refinement from both actual old minima; identity may change and must be audited. No old zero span admitted as activation energy')
    config=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',force_acceptance_eV_A=.0005,
                PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=a['actual_PAW_sha256'],
                production_transport_admitted=False,training_admitted=False,
                files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li3N_cross_endpoint_refinement_P40_v1_20261107';alias='queue_Li3N_cross_endpoint_refinement_v1.py'
    preflight=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if preflight.strip():raise ValueError('Other-task Slurm resource assignment needs inspection')
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';subprocess.run(['scp','-o','BatchMode=yes',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=1,package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),force_acceptance_eV_A=.0005,EDIFF_eV=1e-9,source_original_pair=a['endpoint_max_forces_eV_A'],barrierless_transport_proven=False,CPU_scientific_fallback=False)
    (ROOT/'results/Li3N_cross_endpoint_refinement_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))


if __name__=='__main__':main()
