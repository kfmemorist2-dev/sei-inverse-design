"""Independent raw-output audit of the completed carbonate/phosphate halfstep checks."""
from pathlib import Path
import hashlib
import json
import tempfile
import zipfile
import numpy as np
from pymatgen.io.vasp import Incar
from analyze_elastic import read_tensor
from queue_dedicated_DFT_parity import charge_and_result
from sei import vrh

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_latest.json').read_text())
    records=[]
    for phase in ['Li2CO3','Li3PO4']:
        row=next(r for r in catalog['archives'] if r['phase']==phase and not r.get('kind'))
        path=ROOT/'results/server_bundles'/row['file']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('Raw archive differs')
        prefix='campaigns/bulk_pilot_v1/'+phase+'/'
        with zipfile.ZipFile(path) as z,tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);qa=json.loads(z.read(prefix+'elastic_QA.json'));tensors=[]
            for stage,displacement in [('elastic',.015),('elastic_halfstep',.0075)]:
                leaf=folder/stage;leaf.mkdir()
                for name in ['vasprun.xml','OUTCAR','INCAR']:(leaf/name).write_bytes(z.read(prefix+stage+'/'+name))
                incar=Incar.from_file(leaf/'INCAR')
                if incar['IBRION']!=6 or incar['ISIF']!=3 or incar['NFREE']!=2 or abs(incar['POTIM']-displacement)>1e-12:
                    raise ValueError('Actual native finite-difference workflow differs')
                quantum=charge_and_result(leaf)
                if quantum['charge_e']!=0:raise ValueError('Actual bulk is not neutral')
                tensors.append(read_tensor(leaf/'OUTCAR'))
                if z.read(prefix+stage+'/POSCAR')!=z.read(prefix+'relax/CONTCAR'):raise ValueError('Native tensor parent geometry differs')
            first,half=tensors
            asym=max(float(np.max(np.abs(c-c.T))) for c in tensors)
            error=float(np.linalg.norm(first-half)/np.linalg.norm(half))
            symmetric=(half+half.T)/2;properties=vrh(symmetric)
            if not qa['accepted'] or error>.05 or asym>.1:raise ValueError('Raw halfstep gate failed')
            if not np.allclose(symmetric,qa['Cij_GPa'],atol=1e-8,rtol=0):raise ValueError('Reported tensor differs from raw OUTCAR')
            for name,value in properties.items():
                if abs(value-qa['properties'][name])>1e-7:raise ValueError('Reported VRH differs from raw tensor')
            relax=folder/'relax';relax.mkdir();(relax/'vasprun.xml').write_bytes(z.read(prefix+'relax/vasprun.xml'))
            quantum=charge_and_result(relax)
            force=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(quantum['stress_VASP_kbar']))*.1)
            records.append(dict(phase=phase,archive=row,raw_native_tensor_audit_passed=True,all_displacement_SCF_checks_passed=True,
                tensor_relative_displacement_difference=error,max_asymmetry_GPa=asym,properties=properties,
                parent_relax_max_force_eV_A=force,parent_relax_max_stress_component_GPa=stress,
                parent_force_0p01_stress_0p05_gate_passed=force<=.01 and stress<=.05,
                gamma_soft_mode_flag=qa.get('gamma_soft_mode_flag'),full_phonon_stability_verified=False,
                actual_new_calculations_launched=False,fracture_toughness=None,ionic_conductivity_S_cm=None))
    out=ROOT/'results/new_bulk_elastic_QA_raw_audit_v1';out.mkdir(exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(dict(materials=records,best_multitarget_material=None),indent=2))
    print(json.dumps(records))


if __name__=='__main__':main()
