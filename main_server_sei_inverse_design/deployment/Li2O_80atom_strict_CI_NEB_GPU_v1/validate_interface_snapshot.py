"""Inspect completed SCF force labels from an in-progress interface relaxation.

Partial ionic trajectories are useful force-field probes, never relaxed minima.
"""
from pathlib import Path
import gzip
import hashlib
import io
import json
import os
import xml.etree.ElementTree as ET

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def electron_charge_from_xml(payload):
    """q = neutral PAW valence electron count minus actual NELECT."""
    nelect=None;neutral=None
    try:
        for _,element in ET.iterparse(io.BytesIO(payload),events=('end',)):
            if element.tag=='parameters':
                value=element.find(".//i[@name='NELECT']")
                if value is not None:nelect=float(value.text)
            if element.tag=='atominfo':
                array=element.find("array[@name='atomtypes']")
                if array is None:raise ValueError('Missing PAW valence header')
                fields=[x.text.strip() for x in array.findall('field')]
                n,z=fields.index('atomspertype'),fields.index('valence')
                neutral=sum(float(row.findall('c')[n].text)*float(row.findall('c')[z].text)
                            for row in array.findall('set/rc'))
            if neutral is not None and nelect is not None:return neutral-nelect
    except ET.ParseError as exc:
        raise ValueError('Incomplete electron-count header') from exc
    raise ValueError('Missing electron-count metadata')

def completed_calculations(payload):
    frames=[];nelm=None;closed=False
    try:
        for event,element in ET.iterparse(io.BytesIO(payload),events=('end',)):
            if element.tag=='parameters':
                item=element.find(".//i[@name='NELM']")
                if item is not None:nelm=int(item.text)
            if element.tag=='calculation':
                steps=element.findall('scstep')
                if nelm is None or len(steps)>=nelm:continue
                energy=element.find("energy/i[@name='e_0_energy']")
                free=element.find("energy/i[@name='e_fr_energy']")
                arrays={name:[[float(v) for v in row.text.split()] for row in element.findall(path)]
                    for name,path in dict(basis="structure/crystal/varray[@name='basis']/v",
                        positions="structure/varray[@name='positions']/v",
                        forces="varray[@name='forces']/v",stress="varray[@name='stress']/v").items()}
                if energy is None or free is None or any(not x for x in arrays.values()):continue
                frames.append(dict(**arrays,energy_eV=float(energy.text),free_energy_eV=float(free.text),scf_iterations=len(steps)))
                element.clear()
            if element.tag=='modeling':closed=True
    except ET.ParseError:
        # Only fully closed <calculation> elements already extracted are admitted.
        pass
    return frames,closed

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    import numpy as np
    import torch,sevenn
    from sevenn.calculator import SevenNetCalculator
    from ase import Atoms
    from ase.io import read,write
    from ase.calculators.singlepoint import SinglePointCalculator
    torch.set_num_threads(int(os.environ['SLURM_CPUS_PER_TASK']))
    d=Path(os.environ.get('SEI_PROBE_SOURCE',str(ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101')))
    family=os.environ.get('SEI_PROBE_FAMILY','LiF_Li2S_101_101_interface_termination1')
    geometry_status=os.environ.get('SEI_PROBE_GEOMETRY_STATUS','ionic_relaxation_in_progress')
    out=ROOT/'datasets/interface_snapshot_v1'/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(parents=True,exist_ok=True)
    payload=(d/'vasprun.xml').read_bytes()
    digest=hashlib.sha256(payload).hexdigest()
    with gzip.open(out/'source_vasprun_snapshot.xml.gz','wb') as stream:stream.write(payload)
    charge=electron_charge_from_xml(payload)
    if abs(charge)>1e-6:
        raise ValueError(f'Neutral-only MLIP probe rejects charge {charge:+g}; do not silently relabel a charged defect')
    frames,closed=completed_calculations(payload)
    symbols=read(d/'POSCAR',format='vasp').get_chemical_symbols()
    models=dict(foundation=Path(sevenn.__file__).parent/'pretrained_potentials/SevenNet_0__11Jul2024/checkpoint_sevennet_0.pth',
        bulk_finetune=Path(json.loads((ROOT/'reports/SevenNet_bulk_finetune_candidate.json').read_text())['candidate']))
    calculators={name:SevenNetCalculator(model=str(path),device='cpu') for name,path in models.items()}
    rows=[];labeled=[];issues=[]
    for i,record in enumerate(frames):
        if len(record['positions'])!=len(symbols) or len(record['forces'])!=len(symbols):
            issues.append(dict(frame=i,reason='atom_count_mismatch'));continue
        difference=abs(record['energy_eV']-record['free_energy_eV'])/len(symbols)
        if difference>.0001:
            issues.append(dict(frame=i,reason='E0_F_difference_above_label_gate',difference_eV_atom=difference));continue
        atoms=Atoms(symbols=symbols,cell=record['basis'],scaled_positions=record['positions'],pbc=True)
        f=np.asarray(record['forces'])
        # VASP stress is compressive positive, kbar; ASE is tensile positive,
        # eV/A^3. This sign is essential for comparisons with MLIP virials.
        stress=-np.asarray(record['stress'])*.1/160.21766208
        atoms.info=dict(structure_family=family,
            source_frame=i,source_snapshot_sha256=digest,geometry_status=geometry_status,
            charge_e=float(charge),energy_label='DFT_E0_smearing_bounded',
            E0_free_difference_eV_atom=difference,training_status='held_out_from_bulk_finetune')
        atoms.calc=SinglePointCalculator(atoms,energy=record['energy_eV'],forces=f,stress=stress)
        labeled.append(atoms)
        for name,calc in calculators.items():
            probe=atoms.copy();probe.calc=calc
            fm=probe.get_forces(apply_constraint=False);sm=probe.get_stress(voigt=False)
            rows.append(dict(frame=i,model=name,atoms=len(atoms),
                force_component_MAE_eV_A=float(abs(fm-f).mean()),
                force_component_max_error_eV_A=float(abs(fm-f).max()),
                stress_component_MAE_GPa=float(abs(sm-stress).mean()*160.21766208),
                DFT_max_force_eV_A=float(np.linalg.norm(f,axis=1).max()),
                relaxed_interface=False))
    if labeled:write(out/'interface_neutral.extxyz',labeled,format='extxyz')
    report=dict(snapshot_sha256=digest,source_file=str(d/'vasprun.xml'),XML_document_closed=closed,
        structure_family=family,geometry_status=geometry_status,
        charge_e=float(charge),
        complete_SCF_calculations=len(frames),admitted_label_frames=len(labeled),issues=issues,
        rows=rows,models={k:dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for k,p in models.items()},
        interpretation='Unseen structural-family force probes; not relaxed interface energy or complete domain validation',
        MD_admitted=False,interface_energy=None,fracture_toughness=None)
    (out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    report_name='SevenNet_interface_snapshot_validation.json' if not os.environ.get('SEI_PROBE_SOURCE') else 'SevenNet_'+family+'_snapshot_validation.json'
    (ROOT/'reports'/report_name).write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
