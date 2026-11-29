"""Immutable neutral labels from hashed completed DFT archives, no random split."""
from pathlib import Path
import hashlib
import io
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase import Atoms
from ase.io import write
from ase.calculators.singlepoint import SinglePointCalculator
from pymatgen.io.vasp import Poscar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from validate_interface_snapshot import completed_calculations,electron_charge_from_xml


def labels(payload,symbols,family,provenance,mobile=None):
    charge=electron_charge_from_xml(payload)
    if abs(charge)>1e-6:raise ValueError('Neutral-only pool rejects charged electron contract')
    records,closed=completed_calculations(payload)
    if not closed:raise ValueError('This immutable export requires a completed XML document')
    output=[];issues=[];digest=hashlib.sha256(payload).hexdigest()
    params=ET.fromstring(payload)
    cutoff=float(params.find(".//i[@name='ENCUT']").text)
    for i,r in enumerate(records):
        if len(r['positions'])!=len(symbols) or len(r['forces'])!=len(symbols):raise ValueError('DFT atom count mismatch')
        difference=abs(r['energy_eV']-r['free_energy_eV'])/len(symbols)
        if difference>.0001:
            issues.append(dict(source_frame=i,reason='E0_F_above_0.1meV_atom',difference_eV_atom=difference));continue
        force=np.asarray(r['forces']);stress=-np.asarray(r['stress'])*.1/160.21766208
        atoms=Atoms(symbols=symbols,scaled_positions=r['positions'],cell=r['basis'],pbc=True)
        if not all(np.isfinite(a).all() for a in [force,stress,atoms.positions]):raise ValueError('Nonfinite geometry/label')
        atoms.info.update(structure_family=family,source_frame=i,source_xml_sha256=digest,
            charge_e=float(charge),source_DFT_E0_eV=r['energy_eV'],source_DFT_free_energy_eV=r['free_energy_eV'],
            E0_free_difference_eV_atom=difference,energy_label='DFT_E0_smearing_bounded',ENCUT_eV=cutoff,
            **provenance)
        if mobile is not None:atoms.new_array('mobile_mask',np.array(mobile,bool))
        atoms.calc=SinglePointCalculator(atoms,energy=r['energy_eV'],forces=force,stress=stress)
        output.append(atoms)
    return output,dict(complete_SCF_frames=len(records),admitted_frames=len(output),issues=issues,
        actual_charge_e=charge,XML_document_closed=closed,XML_sha256=digest,ENCUT_eV=cutoff)


def main():
    source=ROOT/'results/server_bundles';manifest=json.loads((source/'manifest.json').read_text())
    bulk=ROOT/'datasets/fourphase_bulk_v2';interface=ROOT/'datasets/interface_full_validation_v2'
    if any(p.exists() and any(p.iterdir()) for p in [bulk,interface]):raise RuntimeError('Immutable export already exists; use a new version')
    for p in [bulk,interface]:p.mkdir(parents=True,exist_ok=True)
    entries={x['phase']:x for x in json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())}
    reports=[]
    for phase in ['LiF','Li2S','Li2O','Li3N']:
        row=next(x for x in manifest['archives'] if x['phase']==phase and 'kind' not in x)
        archive=source/row['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('Archive changed')
        frames=[];stages=[];prefix='campaigns/bulk_pilot_v1/'+phase+'/'
        with zipfile.ZipFile(archive) as z:
            convergence=json.loads(z.read(prefix+'convergence.json'))
            if convergence.get('accepted') is not True:raise ValueError('Bulk numerical convergence not accepted')
            symbols=Poscar.from_str(z.read(prefix+'POSCAR').decode()).structure.species
            symbols=[str(x) for x in symbols]
            for stage in ['relax','elastic','elastic_halfstep']:
                if prefix+stage+'/completed.json' not in z.namelist():continue
                frame,report=labels(z.read(prefix+stage+'/vasprun.xml'),symbols,
                    phase+'_COD_'+str(entries[phase]['cod_id']),
                    dict(phase=phase,source_stage=stage,split_group='fourphase_training_only',
                        source_archive=row['file'],source_archive_sha256=row['sha256']))
                stages.append(dict(stage=stage,**report));frames.extend(frame)
        if not frames:raise ValueError('No admitted neutral frames for '+phase)
        write(bulk/(phase+'.extxyz'),frames,format='extxyz')
        reports.append(dict(phase=phase,frames=len(frames),stages=stages))
    config=dict(phases=reports,train_phases=['LiF','Li2S','Li2O','Li3N'],
        heldout_chemistries=['all_Ag_phases','Li2CO3','Li3PO4'],heldout_structure_families=['all_interfaces','all_multiphase'],
        random_frame_split_allowed=False,energy_units='eV_total',force_units='eV/Angstrom',
        stress_units='eV/Angstrom^3_ASE_tensile_positive',charged_defects_included=False,
        source_manifest_sha256=hashlib.sha256((source/'manifest.json').read_bytes()).hexdigest(),
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in bulk.glob('*.extxyz')},
        training_not_yet_performed=True,production_MD_admitted=False)
    (bulk/'manifest.json').write_text(json.dumps(config,indent=2))
    row=next(x for x in manifest['archives'] if x.get('kind')=='coherent_interface_completed_stages')
    archive=source/row['file'];prefix='campaigns/interface_pilot_v1/'+row['phase']+'/'
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('Interface archive changed')
    with zipfile.ZipFile(archive) as z:
        poscar=Poscar.from_str(z.read(prefix+'POSCAR').decode());meta=json.loads(z.read(prefix+'metadata.json'))
        mobile=np.all(np.array(poscar.selective_dynamics,bool),axis=1)
        if int(mobile.sum())!=meta['mobile_atoms']:raise ValueError('Mobile atom identity mismatch')
        frames,report=labels(z.read(prefix+'vasprun.xml'),[str(s.specie) for s in poscar.structure],
            'LiF_Li2S_coherent_101_101_original_interface',
            dict(source_archive=row['file'],source_archive_sha256=row['sha256'],
                split_group='interface_validation_only',geometry_status='completed_constrained_ionic_relaxation'),mobile)
        native=json.loads(z.read(prefix+'result.json'))
    if not frames:raise ValueError('No completed neutral interface frames')
    write(interface/'frames.extxyz',frames,format='extxyz')
    report.update(structure_family='LiF_Li2S_coherent_101_101_original_interface',
        native_relaxation_result=native,mobile_atoms=int(mobile.sum()),fixed_atoms=int((~mobile).sum()),
        source_archive=row['file'],source_archive_sha256=row['sha256'],
        data_file='frames.extxyz',data_sha256=hashlib.sha256((interface/'frames.extxyz').read_bytes()).hexdigest(),
        forces_include_fixed_atom_constraint_reactions=True,training_admitted=False,production_MD_admitted=False,
        energy_of_adhesion_J_m2=None)
    (interface/'manifest.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(dict(bulk_frame_counts={r['phase']:r['frames'] for r in reports},
        interface_frames=len(frames),fixed_atoms=int((~mobile).sum())),indent=2))


if __name__=='__main__':main()
