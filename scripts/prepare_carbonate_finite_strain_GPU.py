"""Reuse closed strict carbonate geometry; independently validate before 24 strains."""
from pathlib import Path
import hashlib
import json
import shutil
import sys
import tempfile
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Poscar,Kpoints

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from finite_strain_DFT_contract import states
from queue_dedicated_DFT_parity import charge_and_result


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T225210Z.json').read_text())
    source=next(r for r in catalog['archives'] if r['phase']=='Li2CO3' and r.get('kind')=='bulk_seed_GPU_continuation_completed_stages')
    parent_source=next(r for r in catalog['archives'] if r['phase']=='Li2CO3' and not r.get('kind'))
    for item in [source,parent_source]:
        if hashlib.sha256((ROOT/'results/server_bundles'/item['file']).read_bytes()).hexdigest()!=item['sha256']:raise ValueError('Source archive differs')
    prefix='campaigns/bulk_seed_relax_continuation_v1/Li2CO3/job_194870/'
    with zipfile.ZipFile(ROOT/'results/server_bundles'/source['file']) as z,tempfile.TemporaryDirectory() as temp:
        status=json.loads(z.read(prefix+'status.json'))
        if status['stage']!='failed_requires_review' or '137' not in status['error']:raise ValueError('Native terminal failure differs')
        if b'TOTAL ELASTIC MODULI (kBar)' in z.read(prefix+'elastic0/OUTCAR'):raise ValueError('Complete native tensor exists: inspect before new method')
        leaf=Path(temp)
        for name in ['vasprun.xml','INCAR','CONTCAR','KPOINTS']:(leaf/name).write_bytes(z.read(prefix+'relax2/'+name))
        raw=charge_and_result(leaf);atoms=read(leaf/'vasprun.xml',format='vasp-xml');s=Structure.from_file(leaf/'CONTCAR')
        if raw['charge_e']!=0 or raw['NELECT']!=56 or len(atoms)!=12 or s.composition.as_dict()!={'Li':4.0,'C':2.0,'O':6.0}:raise ValueError('Wrong actual neutral carbonate')
        _,distance=find_mic(atoms.positions-s.cart_coords,atoms.cell,pbc=True)
        if max(distance)>1e-6 or not np.allclose(atoms.cell.array,s.lattice.matrix,atol=1e-7,rtol=0):raise ValueError('Actual final geometry differs')
        force=float(np.linalg.norm(raw['forces_eV_A'],axis=1).max());stress=float(abs(raw['stress_VASP_kbar']).max()*.1)
        if force>.005 or stress>.05:raise ValueError('Strict parent geometry not accepted')
        if b'OpenACC runtime initialized' not in z.read(prefix+'relax2/vasp.stdout'):raise ValueError('Actual parent GPU evidence absent')
        reported=json.loads(z.read(prefix+'relax2/completed.json'))
        if abs(raw['energy_eV']-reported['energy_eV'])>1e-7 or abs(force-reported['max_force_eV_A'])>1e-7 or not np.allclose(raw['stress_VASP_kbar']*.1,reported['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Reported strict geometry differs')
        payload=(leaf/'CONTCAR').read_bytes();incar=Incar.from_file(leaf/'INCAR');mesh=(leaf/'KPOINTS').read_bytes();k=Kpoints.from_file(leaf/'KPOINTS')
        if incar['ENCUT']!=1050 or list(k.kpts[0])!=[10,10,7] or k.style.name!='Gamma' or any(k.kpts_shift):raise ValueError('Expected unchanged converged cut/k')
        xml_digest=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest()
    with zipfile.ZipFile(ROOT/'results/server_bundles'/parent_source['file']) as z:
        paw=json.loads(z.read('campaigns/bulk_pilot_v1/Li2CO3/paw_metadata.json'))
    out=ROOT/'deployment/carbonate_finite_strain_GPU_v1';out.mkdir(exist_ok=False)
    (out/'parent_POSCAR').write_bytes(payload);(out/'KPOINTS').write_bytes(mesh)
    for key in ['NFREE','LEPSILON','LCALCEPS']:
        if key in incar:del incar[key]
    incar.update(IBRION=2,ISIF=2,NSW=200,POTIM=.2,EDIFF=1e-8,EDIFFG=-.003,NELECT=56,NCORE=1,NPAR=1,KPAR=1);incar.write_file(out/'INCAR')
    points=states()
    for point in points:
        strained=s.copy();strained.lattice=s.lattice.matrix@np.asarray(point['deformation_gradient']).T
        name=f"point_{point['index']:02d}_POSCAR";Poscar(strained).write_file(out/name);point['POSCAR_file']=name
    for name in ['sei.py','scripts/finite_strain_DFT_contract.py','scripts/run_bulk_pilot.py','scripts/normalize_VASP_text_inputs.py']:shutil.copy2(ROOT/name,out/Path(name).name)
    for p in out.iterdir():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    config=dict(case=out.name,phase='Li2CO3',atoms=12,charge_e=0,NELECT=56,method='24_relaxed_ion_Green_Lagrange_strains_and_second_Piola_stress',
        baseline_archive=source,baseline_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),baseline_XML_sha256=xml_digest,
        strict_parent_force_eV_A=force,strict_parent_stress_component_GPa=stress,strict_parent_geometry_gate_accepted=True,
        native_failure_job=194870,native_failure_repeated=False,ENCUT_eV=1050,kmesh=[10,10,7],
        private_PAW_source='campaigns/bulk_pilot_v1/Li2CO3/POTCAR',expected_PAW_metadata=paw,
        required_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
        points=points,force_limit_eV_A=.005,tensor_relative_range_limit=.05,tensor_asymmetry_limit_GPa=.1,B_G_range_limit=.15,
        literature_method='de_Jong_2015_additional_related_method_not_author_original_code',lowered_ENCUT_or_kmesh=False,
        already_closed_parent_relaxations_repeated=False,production_MD_admitted=False,training_admitted=False,
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2,allow_nan=False))
    quality=ROOT/'results/carbonate_strict_GPU_geometry_v1';quality.mkdir(exist_ok=False)
    (quality/'analysis.json').write_text(json.dumps({k:config[k] for k in ['phase','baseline_archive','baseline_CONTCAR_sha256','baseline_XML_sha256','strict_parent_force_eV_A','strict_parent_stress_component_GPa','strict_parent_geometry_gate_accepted']},indent=2))
    (quality/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print('Strict carbonate actual XML/geometry passed; 24 same-precision GPU strain inputs frozen.')


if __name__=='__main__':main()
