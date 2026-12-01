from pathlib import Path
import hashlib
import json
import os
import sys
import tarfile
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import run,save
from validate_interface_snapshot import electron_charge_from_xml
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
    campaign=ROOT/'campaigns/registry_force_DFT_v1'
    meta=json.loads((campaign/'manifest.json').read_text())[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    folder=campaign/meta['case'];state=dict(stage='static_SCF',job_id=os.environ['SLURM_JOB_ID'],production_MD_admitted=False)
    save(folder/'status.json',state)
    try:
        if hashlib.sha256((folder/'POSCAR').read_bytes()).hexdigest()!=meta['POSCAR_sha256']:raise ValueError('Frozen query geometry changed')
        hashes={}
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            with (folder/'POTCAR').open('wb') as stream:
                for species in meta['paw_order']:
                    payload=archive.extractfile(species+'/POTCAR').read();stream.write(payload)
                    hashes[species]=hashlib.sha256(payload).hexdigest()
        # Input and run directories must differ: helper copies POSCAR/POTCAR.
        calculation=folder/'static';calculation.mkdir(exist_ok=True)
        import shutil
        for name in ['INCAR','KPOINTS']:shutil.copy2(folder/name,calculation/name)
        result=run(calculation,folder/'POSCAR',folder/'POTCAR')
        payload=(calculation/'vasprun.xml').read_bytes()
        if electron_charge_from_xml(payload)!=0:raise ValueError('Query charge not neutral')
        tree=ET.fromstring(payload);last=tree.findall('calculation')[-1]
        forces=[[float(v) for v in row.text.split()] for row in last.findall("varray[@name='forces']/v")]
        free=float(last.find("energy/i[@name='e_fr_energy']").text)
        native_stress=result.pop('stress_GPa')
        result.update(stage='DFT_single_point_complete_unrelaxed_geometry',forces_eV_A=forces,
            stress_VASP_compressive_GPa=native_stress,
            stress_ASE_tensile_eV_A3=[[-v/160.21766208 for v in row] for row in native_stress],
            free_energy_eV=free,E0_F_difference_eV_atom=abs(result['energy_eV']-free)/meta['atoms'],
            charge_e=0,paw_sha256=hashes,XML_sha256=hashlib.sha256(payload).hexdigest(),
            metadata=meta,training_admitted=False,production_MD_admitted=False)
        save(folder/'result.json',result);save(folder/'status.json',dict(state,stage=result['stage']))
    except Exception as exc:save(folder/'status.json',dict(state,stage='failed',error=str(exc)));raise

if __name__=='__main__':main()
