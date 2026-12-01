"""Independent HSE06 electronic screen on fixed PBE-relaxed AgF geometry.

These energies never enter the PBE force-field pool or Li-reaction table.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import sys
import xml.etree.ElementTree as ET

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import run,save
from validate_interface_snapshot import electron_charge_from_xml


def band_edges(root):
    nelect=float(root.find("parameters//i[@name='NELECT']").text)
    nocc=int(round(nelect/2))
    if abs(nelect/2-nocc)>1e-8:raise ValueError('Requires even nonspin electron count')
    sets=root.findall('calculation')[-1].findall('eigenvalues/array/set/set/set')
    bands=[[float(row.text.split()[0]) for row in k.findall('r')] for k in sets]
    if not bands or any(len(b)<=nocc for b in bands):raise ValueError('Missing bands above integer filling')
    vbm=max(b[nocc-1] for b in bands);cbm=min(b[nocc] for b in bands)
    return dict(VBM_eV=vbm,CBM_eV=cbm,integer_filling_indirect_gap_eV=cbm-vbm,
        sampled_kpoints=len(bands),NELECT=nelect,occupation_definition='ISPIN=1 integer filling; sampled mesh only')


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    parent=ROOT/'campaigns/bulk_pilot_v1/AgF'
    chosen=json.loads((parent/'convergence.json').read_text())
    relaxation=json.loads((parent/'relax/completed.json').read_text())
    if not chosen['accepted'] or relaxation['max_force_eV_A']>.012:
        raise ValueError('Need converged PBE parent geometry')
    case=int(os.environ['SLURM_ARRAY_TASK_ID'])
    mesh,cut=[(4,950),(6,950),(6,1050)][case]
    d=ROOT/'campaigns/electronic_hybrid_v1'/f'AgF_k{mesh}_c{cut}'
    d.mkdir(parents=True,exist_ok=True)
    text=(parent/'relax/INCAR').read_text()
    replacements=dict(ENCUT=str(cut),IBRION='-1',NSW='0',ISIF='2',SIGMA='0.01',ISYM='2',
        ALGO='Damped',NELM='240',EDIFF='1e-7',LHFCALC='.TRUE.',AEXX='0.25',HFSCREEN='0.2',
        TIME='0.4',PRECFOCK='Normal',GGA='PE',ISPIN='1',LWAVE='.FALSE.',LCHARG='.FALSE.')
    for key,value in replacements.items():
        pattern=r'^'+re.escape(key)+r'\s*=.*$'
        if re.search(pattern,text,flags=re.M):text=re.sub(pattern,f'{key} = {value}',text,flags=re.M)
        else:text+='\n'+key+' = '+value+'\n'
    (d/'INCAR').write_text(text)
    (d/'KPOINTS').write_text(f'Hybrid Gamma mesh\n0\nGamma\n{mesh} {mesh} {mesh}\n0 0 0\n')
    source=parent/'relax/CONTCAR'
    provenance=dict(job_id=os.environ['SLURM_JOB_ID'],phase='AgF',method='HSE06_PAW54_scalar_relativistic_no_SOC',
        structure_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        parent_method='PBE_PAW54_geometry',ENCUT_eV=cut,kmesh=[mesh]*3,
        symmetry='ISYM=2; equivalent kpoints only',production_accepted=False,
        PBE_learning_pool_admitted=False,PBE_reaction_energy_admitted=False,
        citations=['https://vasp.at/wiki/index.php/List_of_hybrid_functionals',
            'https://vasp.at/wiki/index.php/LHFCALC'])
    save(d/'provenance.json',provenance);save(d/'status.json',dict(stage='hybrid_static',**provenance))
    try:
        result=run(d,source,parent/'POTCAR')
        payload=(d/'vasprun.xml').read_bytes()
        if abs(electron_charge_from_xml(payload))>1e-6:raise ValueError('Nonneutral electronic probe')
        result.update(band_edges(ET.fromstring(payload)))
        result.update(provenance,stage='HSE06_single_point_complete_requires_k_cutoff_and_physical_validation',
            electronic_conductivity_S_cm=None,insulation_validated=False,
            limitations=['Fixed PBE geometry','No SOC','Band gap is not electronic conductivity',
                'k mesh and cutoff comparisons required','No defect/interface leakage model'])
        save(d/'result.json',result);save(d/'status.json',result)
        print(json.dumps(result,indent=2))
    except Exception as exc:
        save(d/'status.json',dict(stage='failed',error=str(exc),**provenance));raise


if __name__=='__main__':main()
