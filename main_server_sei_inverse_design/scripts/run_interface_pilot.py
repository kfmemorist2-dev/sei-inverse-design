from pathlib import Path
import json
import os
import sys
import tarfile
import subprocess

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import parse_static,save,mpi_rank_count,single_node_mpi_environment

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    d=ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101'
    meta=json.loads((d/'metadata.json').read_text())
    with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
        with (d/'POTCAR').open('wb') as target:
            for species in meta['paw_order']: target.write(archive.extractfile(species+'/POTCAR').read())
    save(d/'status.json',dict(stage='relaxation',job_id=os.environ['SLURM_JOB_ID'],production_accepted=False))
    if not os.getenv('SEI_POSTPROCESS_ONLY'):
        with (d/'vasp.stdout').open('w') as stream:
            subprocess.run(['mpirun','-np',mpi_rank_count(),
                '/public/software/somepackages/VASP/vasp.6.4.2/bin/vasp_std'],cwd=d,
                stdout=stream,stderr=subprocess.STDOUT,check=True,env=single_node_mpi_environment())
    result=parse_static(d)
    # Report residual forces on the actual mobile subset. Fixed-end forces are
    # constraint reactions and must not be used as an optimizer failure gate.
    import xml.etree.ElementTree as ET
    tree=ET.parse(d/'vasprun.xml')
    forces=tree.getroot().findall('calculation')[-1].findall("varray[@name='forces']/v")
    lines=(d/'POSCAR').read_text().splitlines()
    flags=[line.split()[3:6] for line in lines[9:9+meta['atoms']]]
    mobile=[i for i,f in enumerate(flags) if f==['T','T','T']]
    if len(mobile)!=meta['mobile_atoms']: raise ValueError('Selective-dynamics mask mismatch')
    result['mobile_max_force_eV_A']=max(sum(float(x)**2 for x in forces[i].text.split())**.5 for i in mobile)
    result.update(stage='relaxation_complete_requires_numerical_and_surface_QA',
        relaxed=result['mobile_max_force_eV_A']<=.045,metadata=meta,production_accepted=False)
    save(d/'result.json',result); save(d/'status.json',result)

if __name__=='__main__':main()
