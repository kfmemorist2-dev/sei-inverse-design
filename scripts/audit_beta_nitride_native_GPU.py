"""Reconstruct the completed ideal beta-nitride GPU tensors from raw outputs."""
from pathlib import Path
import hashlib
import json
import re
import sys
import tempfile
import zipfile
import numpy as np
from pymatgen.io.vasp import Incar
from native_elastic_contract import read_native_tensor,assess_tensor
from queue_dedicated_DFT_parity import charge_and_result
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import vrh


def replay():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T122302Z.json').read_text())
    record=next(r for r in catalog['archives'] if r.get('kind')=='polymorph_GPU_continuation_completed_stages' and r['phase']=='beta_Li3N_ideal')
    path=ROOT/'results/server_bundles'/record['file']
    if hashlib.sha256(path.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Raw archive differs')
    prefix='campaigns/polymorph_relax_continuation_v1/beta_Li3N_ideal/job_194841/'
    with zipfile.ZipFile(path) as z,tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp);tensors=[]
        result=json.loads(z.read(prefix+'result.json'));state=json.loads(z.read(prefix+'status.json'))
        if state['stage']!='elastic_QA_complete' or not result['accepted']:raise ValueError('Expected terminal accepted result')
        for stage,potim in [('elastic0',.015),('elastic1',.0075)]:
            leaf=folder/stage;leaf.mkdir()
            for name in ['OUTCAR','vasprun.xml','INCAR']:(leaf/name).write_bytes(z.read(prefix+stage+'/'+name))
            incar=Incar.from_file(leaf/'INCAR')
            if (incar['IBRION'],incar['ISIF'],incar['NFREE'])!=(6,3,2) or abs(incar['POTIM']-potim)>1e-12:raise ValueError('Native workflow differs')
            quantum=charge_and_result(leaf)
            if quantum['NELECT']!=28 or quantum['charge_e']!=0 or len(quantum['forces_eV_A'])!=8:raise ValueError('Wrong ideal neutral beta cell')
            if z.read(prefix+stage+'/POSCAR')!=z.read(prefix+'relax2/CONTCAR'):raise ValueError('Tensor geometry differs')
            backend=json.loads(z.read(prefix+stage+'/GPU_backend.json'))
            if backend['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698' or backend['CPU_fallback_allowed']:raise ValueError('Actual GPU backend differs')
            if b'OpenACC runtime initialized' not in z.read(prefix+stage+'/vasp.stdout'):raise ValueError('Native GPU runtime proof absent')
            tensors.append(read_native_tensor(leaf/'OUTCAR'))
        comparison=assess_tensor(*tensors,.05,denominator='result')
        if not comparison['accepted'] or not np.allclose(tensors[1],result['Cij_GPa'],atol=1e-8,rtol=0):raise ValueError('Raw Cij comparison failed')
        properties=vrh((tensors[1]+tensors[1].T)/2)
        for name,value in properties.items():
            if abs(value-result['properties'][name])>1e-7:raise ValueError('VRH/report differs')
        imaginary=[float(v) for v in re.findall(r'f/i=\s*([\d.]+)\s*THz',(folder/'elastic1/OUTCAR').read_text(errors='replace'))]
        leaf=folder/'relax2';leaf.mkdir();(leaf/'vasprun.xml').write_bytes(z.read(prefix+'relax2/vasprun.xml'))
        relaxed=charge_and_result(leaf);force=float(np.linalg.norm(relaxed['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(relaxed['stress_VASP_kbar']))*.1)
        if force>.005 or stress>.05:raise ValueError('Strict parent geometry failed')
    report=dict(phase='beta_Li3N_ideal',raw_native_tensor_audit_passed=True,source_archive=record,
        properties=properties,tensor_comparison=comparison,parent_force_eV_A=force,parent_stress_component_GPa=stress,
        calibration_raw_evidence='results/native_GPU_elastic_main_gpu03_v1/analysis.json',
        all_displacement_SCF_checks_passed=True,full_phonon_stability_verified=False,
        gamma_imaginary_frequencies_THz=imaginary,gamma_soft_mode_flag=any(v>.6 for v in imaginary),
        structure_scope=result['structure_scope'],ionic_conductivity_S_cm=None,fracture_toughness=None,
        production_transport_admitted=False)
    return report, tensors[1]


def main():
    report, _ = replay()
    out=ROOT/'results/beta_Li3N_native_GPU_raw_audit_v1';out.mkdir(exist_ok=True)
    (out/'analysis.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
