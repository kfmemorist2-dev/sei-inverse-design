"""Separate raw audit of the user-confirmed fixed-ion phosphate pilot, never relaxed-ion admission."""
from pathlib import Path
from collections import Counter
import hashlib
import io
import json
import sys
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import cauchy_to_second_piola
from finite_strain_DFT_contract import states,ORDER
from queue_dedicated_DFT_parity import charge_and_result

CASE='Li3PO4_DFT_elastic_pilot_P40_v1_20261106'


def sha(data):return hashlib.sha256(data).hexdigest()


def geom_equal(a,b):
    if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):
        raise ValueError('Actual ordered geometry/cell differs')
    _,dist=find_mic(a.positions-b.positions,a.cell,pbc=True)
    if max(dist)>1e-5:raise ValueError('Actual frozen ion moved')


def parse_leaf(z,prefix,expected_kmesh=(5,5,5)):
    raw={name:z.read(prefix+'/'+name) for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml','OUTCAR','vasp.stdout']}
    if b'General timing and accounting' not in raw['OUTCAR'] or b'OpenACC runtime initialized' not in raw['vasp.stdout']:
        raise ValueError('Normal VASP termination/GPU runtime evidence absent')
    tree=ET.fromstring(raw['vasprun.xml'])
    with tempfile.TemporaryDirectory() as tmp:
        leaf=Path(tmp)
        for name in ['INCAR','vasprun.xml']:(leaf/name).write_bytes(raw[name])
        q=charge_and_result(leaf)
        atoms=read(leaf/'vasprun.xml',format='vasp-xml')
    initial=read(io.StringIO(raw['POSCAR'].decode()),format='vasp')
    contcar=read(io.StringIO(raw['CONTCAR'].decode()),format='vasp')
    geom_equal(atoms,contcar)
    if Counter(atoms.get_chemical_symbols())!=Counter(Li=6,O=8,P=2) or q['charge_e']!=0 or q['NELECT']!=76:
        raise ValueError('Not neutral sixteen-atom phosphate')
    values={line.split('=',1)[0].strip().upper():line.split('=',1)[1].strip().upper() for line in raw['INCAR'].decode().splitlines() if '=' in line}
    cutoff=float(tree.find("parameters//i[@name='ENMAX']").text)
    mesh=raw['KPOINTS'].decode().splitlines()
    if cutoff!=700 or float(values['ENCUT'])!=700 or list(map(int,mesh[3].split()))!=list(expected_kmesh) or not mesh[2].lower().startswith('g') or (len(mesh)>4 and any(float(v) for v in mesh[4].split())):
        raise ValueError('Actual separate-pilot precision differs')
    if values.get('GGA')!='PE' or int(values['ISPIN'])!=1 or any(values.get(k,'FALSE') in ['TRUE','.TRUE.','T'] for k in ['LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU']):
        raise ValueError('Different Hamiltonian branch')
    array=tree.find("atominfo/array[@name='atomtypes']");fields=[f.text.strip() for f in array.findall('field')]
    paw=[]
    for row in array.findall('set/rc'):
        entry={k:v.text.strip() for k,v in zip(fields,row.findall('c'))}
        if entry['pseudopotential'].split()[1].split('_')[0]!=entry['element']:raise ValueError('PAW slot/element mismatch')
        paw.append(entry)
    if not all(np.isfinite(v).all() for v in [q['forces_eV_A'],q['stress_VASP_kbar'],np.array(q['energy_eV'])]):raise ValueError('Nonfinite actual derivatives')
    return dict(raw=raw,tree=tree,quantum=q,initial=initial,atoms=atoms,values=values,PAW=paw)


def main():
    out=ROOT/'results/external_P40_root_job74_raw_audit_v1'
    receipt=json.loads((out/'collection_receipt.json').read_text());archive=out/'raw_checkpoint.zip'
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Transferred archive differs')
    prefix='deployment/'+CASE
    samples=[];stresses={};reference_inputs=None;reference_PAW=None
    with zipfile.ZipFile(archive) as z:
        if any(Path(n).name in ['POTCAR','WAVECAR','CHGCAR','CHG'] for n in z.namelist()):raise ValueError('Excluded private/cache payload present')
        config=json.loads(z.read(prefix+'/manifest.json'))
        queue='queue/'+CASE
        if json.loads(z.read(queue+'/status.json'))['stage']!='complete':raise ValueError('Pilot not closed')
        completions=[json.loads(line) for line in z.read(queue+'/cases.jsonl').decode().splitlines() if line.strip()]
        if len(config['cases'])!=24 or len(completions)!=24 or {v['case'] for v in completions}!=set(config['cases']):raise ValueError('Missing or duplicate closed cases')
        parent_prefix='deployment/phase_bulk_DFT_P40_v1_20261106/Li3PO4'
        if sha(z.read(parent_prefix+'/CONTCAR'))!=config['source_sha256']:raise ValueError('Actual neutral-parent lineage differs')
        parent=parse_leaf(z,parent_prefix,expected_kmesh=(3,3,3));ref=parent['atoms'];ordered_ref=ref[np.argsort(ref.get_chemical_symbols())]
        expected={(s['magnitude'],s['component'],s['sign']):s for s in states()}
        for name,spec in sorted(config['cases'].items()):
            key=(spec['magnitude'],spec['component'],spec['sign'])
            if key not in expected or key in stresses:raise ValueError('Wrong or duplicate strain state')
            f=np.array(expected[key]['deformation_gradient'])
            if not np.allclose(f,spec['deformation_gradient'],atol=1e-12,rtol=0):raise ValueError('Wrong finite strain convention')
            parsed=parse_leaf(z,prefix+'/'+name);raw=parsed['raw'];q=parsed['quantum'];v=parsed['values']
            if sha(raw['POSCAR'])!=spec['POSCAR_sha256']:raise ValueError('Actual prescribed strain input differs')
            if [int(v[k]) for k in ['IBRION','NSW','ISIF','ISYM']]!=[-1,0,2,2] or float(v['EDIFF'])!=1e-6 or len(parsed['tree'].findall('calculation'))!=1:
                raise ValueError('Not the declared single frozen-ion static response')
            desired=ordered_ref.copy();desired.set_cell(ordered_ref.cell.array@f.T,scale_atoms=True)
            geom_equal(parsed['initial'],desired);geom_equal(parsed['atoms'],parsed['initial'])
            actual_inputs={k:sha(raw[k]) for k in ['INCAR','KPOINTS']}
            if reference_inputs is None:reference_inputs=actual_inputs;reference_PAW=parsed['PAW']
            if actual_inputs!=reference_inputs or parsed['PAW']!=reference_PAW or parsed['PAW']!=parent['PAW']:raise ValueError('Case method/PAW differs')
            sigma=-q['stress_VASP_kbar']*.1;stresses[key]=cauchy_to_second_piola(sigma,f)[ORDER]
            samples.append(dict(case=name,**spec,XML_sha256=sha(raw['vasprun.xml']),CONTCAR_sha256=sha(raw['CONTCAR']),energy_eV=q['energy_eV'],
                Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),closed_SCF=True,ions_frozen=True))
    tensors={m:np.column_stack([(stresses[(m,j,1)]-stresses[(m,j,-1)])/(2*m) for j in range(6)]) for m in [.005,.01]}
    combined=sum(m*m*c for m,c in tensors.items())/sum(m*m for m in tensors)
    report=dict(separate_root_job=74,user_confirmed_separate_task=True,all_24_frozen_point_raw_audits_passed=True,archive_sha256=receipt['sha256'],
        phase_composition='Li6P2O8',atoms=16,NELECT=76,charge_e=0,ENCUT_eV=700,kmesh=[5,5,5],EDIFF_eV=1e-6,ISYM=2,
        parent_XML_sha256=sha(parent['raw']['vasprun.xml']),parent_CONTCAR_sha256=config['source_sha256'],PAW_metadata=reference_PAW,
        parent_relaxation_kmesh=[3,3,3],strain_static_kmesh=[5,5,5],same_mesh_unstrained_center_available=False,
        parent_max_force_eV_A=float(np.linalg.norm(parent['quantum']['forces_eV_A'],axis=1).max()),
        parent_max_abs_stress_GPa=float(abs(parent['quantum']['stress_VASP_kbar']).max()*.1),
        frozen_ion_C_raw_GPa=combined.tolist(),frozen_ion_C_half_range_raw_GPa=tensors[.005].tolist(),
        tensor_maximum_asymmetry_GPa=float(abs(combined-combined.T).max()),
        relative_tensor_range_difference=float(np.linalg.norm(combined-tensors[.005])/np.linalg.norm(tensors[.005])),
        parent_force_005_check_passed=bool(np.linalg.norm(parent['quantum']['forces_eV_A'],axis=1).max()<=.005),
        tensor_asymmetry_01_GPa_check_passed=bool(abs(combined-combined.T).max()<=.1),
        samples=samples,relaxed_ion_tensor_admitted=False,strict_first_stage_elastic_admitted=False,production_MD_admitted=False,
        ionic_conductivity_S_cm=None,fracture_toughness=None,
        limitation='Separate fixed-ion response at 700eV/k5 cubed. Not the strict relaxed-ion original/gamma tensor; parent/cutoff/k and stress numerical controls not independently converged here. GPU runtime present in all raw stdout; per-point UUID utilization and immutable executed driver were not recorded by this separate workflow.')
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps({k:v for k,v in report.items() if k not in ['samples','frozen_ion_C_raw_GPa','frozen_ion_C_half_range_raw_GPa','PAW_metadata']}))


if __name__=='__main__':main()
