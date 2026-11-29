"""Independent audit of the closed strict gamma-Li3PO4 relaxation stages."""
from pathlib import Path
import hashlib
import json
import tempfile
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T161310Z.json').read_text())
    record=next(r for r in catalog['archives'] if r['phase']=='gamma_Li3PO4' and r.get('kind')=='polymorph_GPU_continuation_completed_stages')
    parent=next(r for r in catalog['archives'] if r['phase']=='gamma_Li3PO4' and r.get('kind')=='polymorph_GPU_completed_stages')
    archives=[]
    for item in [record,parent]:
        p=ROOT/'results/server_bundles'/item['file']
        if hashlib.sha256(p.read_bytes()).hexdigest()!=item['sha256']:raise ValueError('Scientific source archive differs')
        archives.append(p)
    prefix='campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/'
    source_prefix='campaigns/polymorph_GPU_LF_v2/gamma_Li3PO4/'
    evidence=[];last=None
    with zipfile.ZipFile(archives[0]) as raw,zipfile.ZipFile(archives[1]) as old,tempfile.TemporaryDirectory() as tmp:
        status=json.loads(raw.read(prefix+'status.json'))
        position=old.read(source_prefix+'relax/CONTCAR')
        if hashlib.sha256(position).hexdigest()!=status['source_CONTCAR_sha256']:raise ValueError('Original relaxed source geometry differs')
        chosen=status['parent_convergence']['chosen'];kpoints=old.read(source_prefix+chosen+'/KPOINTS')
        for stage in ['relax1','relax2']:
            leaf=Path(tmp)/stage;leaf.mkdir()
            for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(raw.read(prefix+stage+'/'+name))
            if (leaf/'POSCAR').read_bytes()!=position or (leaf/'KPOINTS').read_bytes()!=kpoints:raise ValueError('Relaxation continuation or kmesh changed')
            incar=Incar.from_file(leaf/'INCAR')
            if (incar['IBRION'],incar['ISIF'],incar['ISPIN'])!=(2,3,1) or str(incar['GGA']).upper()!='PE':raise ValueError('Actual PBE cell relaxation differs')
            if incar['EDIFF']!=1e-8 or incar['EDIFFG']!=-.003 or incar['ENCUT']!=1050:raise ValueError('Actual strict numerical settings differ')
            if any(incar.get(k,False) for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Unexpected electronic method')
            backend=json.loads(raw.read(prefix+stage+'/GPU_backend.json'))
            if backend['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698' or backend['Slurm_job_id']!='194844' or backend['CPU_fallback_allowed']:raise ValueError('GPU execution provenance differs')
            if b'OpenACC runtime initialized' not in raw.read(prefix+stage+'/vasp.stdout'):raise ValueError('Actual GPU runtime initialization absent')
            quantum=charge_and_result(leaf);reported=json.loads(raw.read(prefix+stage+'/completed.json'))
            atoms=read(leaf/'vasprun.xml',format='vasp-xml');contcar=read(leaf/'CONTCAR',format='vasp')
            if len(atoms)!=32 or quantum['NELECT']!=152 or quantum['charge_e']!=0 or atoms.get_chemical_symbols()!=contcar.get_chemical_symbols():raise ValueError('Actual neutral phosphate composition differs')
            if not np.allclose(atoms.cell.array,contcar.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual final cell differs')
            _,distance=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
            if max(distance)>1e-6:raise ValueError('Actual final positions differ')
            structure=Structure.from_file(leaf/'CONTCAR')
            if structure.composition.as_dict()!={'Li':12.0,'P':4.0,'O':16.0}:raise ValueError('Actual formula differs')
            force=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max());stress=quantum['stress_VASP_kbar']*.1
            if not np.isfinite(stress).all() or not np.isfinite(force):raise ValueError('Nonfinite derivative')
            if abs(force-reported['max_force_eV_A'])>1e-7 or abs(quantum['energy_eV']-reported['energy_eV'])>1e-7 or not np.allclose(stress,reported['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Reported relaxation differs from raw XML')
            last=dict(stage=stage,energy_eV=quantum['energy_eV'],max_force_eV_A=force,max_stress_component_GPa=float(abs(stress).max()),
                charge_e=quantum['charge_e'],NELECT=quantum['NELECT'],kmesh=list(Kpoints.from_file(leaf/'KPOINTS').kpts[0]),
                space_group_by_tolerance={str(t):SpacegroupAnalyzer(structure,symprec=t).get_space_group_number() for t in [.001,.01]},
                XML_sha256=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest(),
                CONTCAR_sha256=hashlib.sha256((leaf/'CONTCAR').read_bytes()).hexdigest(),all_SCF_steps_passed=True)
            evidence.append(last);position=(leaf/'CONTCAR').read_bytes()
    passed=last['max_force_eV_A']<=.005 and last['max_stress_component_GPa']<=.05
    if not passed:raise ValueError('Strict parent geometry gate failed')
    report=dict(phase='gamma_Li3PO4',source_archive=record,parent_archive=parent,strict_parent_geometry_gate_accepted=passed,
        source_convergence_choice=chosen,stages=evidence,actual_GPU_backend_verified=True,
        native_node_calibration='results/native_GPU_elastic_main_gpu04_v1/analysis.json',
        final_elasticity_QA_accepted=False,Cij_GPa=None,E_GPa=None,ionic_conductivity_S_cm=None,fracture_toughness=None,
        full_phonon_stability_verified=False,production_MD_admitted=False,new_quantum_calculations=0,
        executed_analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    output=ROOT/'results/gamma_phosphate_strict_GPU_geometry_v1';output.mkdir(exist_ok=False)
    (output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(report))


if __name__=='__main__':main()
