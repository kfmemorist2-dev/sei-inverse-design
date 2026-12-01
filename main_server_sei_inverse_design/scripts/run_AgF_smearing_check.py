"""Check Fermi-smearing sensitivity where E0 and free-energy labels differ."""
from pathlib import Path
import json
import os
import re
import shutil
import sys
import xml.etree.ElementTree as ET

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import run,save

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    parent=ROOT/'campaigns/bulk_pilot_v1/AgF'
    case=int(os.environ['SLURM_ARRAY_TASK_ID']);sigma=[.02,.01][case]
    d=parent/('sigma'+str(sigma).replace('.','p'));d.mkdir(exist_ok=True)
    text=(parent/'relax/INCAR').read_text()
    text=re.sub(r'^SIGMA\s*=.*$',f'SIGMA = {sigma}',text,flags=re.M)
    text=re.sub(r'^IBRION\s*=.*$','IBRION = -1',text,flags=re.M)
    text=re.sub(r'^NSW\s*=.*$','NSW = 0',text,flags=re.M)
    (d/'INCAR').write_text(text)
    shutil.copy2(parent/'relax/KPOINTS',d/'KPOINTS')
    result=run(d,parent/'relax/CONTCAR',parent/'POTCAR')
    root=ET.parse(d/'vasprun.xml').getroot()
    last=root.findall('calculation')[-1]
    free=float(last.find("energy/i[@name='e_fr_energy']").text)
    nelect=float(root.find("parameters//i[@name='NELECT']").text)
    nocc=int(round(nelect/2))
    gap=None
    if abs(nelect/2-nocc)<1e-6:
        sets=last.findall("eigenvalues/array/set/set/set")
        bands=[[float(row.text.split()[0]) for row in k.findall('r')] for k in sets]
        if bands and all(len(b)>nocc for b in bands):
            gap=min(b[nocc] for b in bands)-max(b[nocc-1] for b in bands)
    result.update(SIGMA_eV=sigma,free_energy_eV=free,
        E0_free_difference_eV_atom=abs(result['energy_eV']-free)/2,
        fixed_occupation_indirect_gap_eV=gap,
        metallic_band_overlap=bool(gap<0) if gap is not None else None,
        gap_definition='Nonspin integer filling CBM minus VBM on sampled k mesh',
        electronic_conductivity=None,training_admitted=False)
    save(d/'smearing_check.json',result);print(json.dumps(result,indent=2))

if __name__=='__main__':main()
