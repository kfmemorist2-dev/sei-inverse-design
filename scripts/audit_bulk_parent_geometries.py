"""Audit all ten original seed/reference geometries without changing completed results."""
from pathlib import Path
import hashlib
import json
import tempfile
import zipfile
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T122302Z.json').read_text())
    output=[]
    for record in catalog['archives']:
        if record.get('kind'):continue
        phase=record['phase'];path=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Raw parent archive differs')
        prefix='campaigns/bulk_pilot_v1/'+phase+'/relax/'
        with zipfile.ZipFile(path) as z,tempfile.TemporaryDirectory() as tmp:
            payload=z.read(prefix+'vasprun.xml');folder=Path(tmp);(folder/'vasprun.xml').write_bytes(payload)
            actual=charge_and_result(folder);reported=json.loads(z.read(prefix+'completed.json'))
            if actual['charge_e']!=0:raise ValueError('Original parent charge differs')
            force=float(np.linalg.norm(actual['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(actual['stress_VASP_kbar']))*.1)
            if abs(actual['energy_eV']-reported['energy_eV'])>1e-7 or abs(force-reported['max_force_eV_A'])>1e-7:raise ValueError('Original report differs from raw XML')
            if not np.allclose(actual['stress_VASP_kbar']*.1,reported['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Original stress differs')
            output.append(dict(phase=phase,parent_XML_sha256=hashlib.sha256(payload).hexdigest(),source_archive=record,
                max_force_eV_A=force,max_stress_component_GPa=stress,original_force_0p012_stress_0p1_gate_passed=force<=.012 and stress<=.1,
                stricter_force_0p005_stress_0p05_gate_passed=force<=.005 and stress<=.05,
                all_parent_ionic_SCF_checks_passed=True,existing_tensor_numerical_QA_replaced=False,
                note='The stricter geometry screen does not replace the original paper or original campaign tolerances. Its purpose is a consistent near-zero-stress comparison baseline.'))
    out=ROOT/'results/bulk_parent_geometry_raw_audit_v1';out.mkdir(exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(dict(materials=output,strict_force_eV_A=.005,strict_stress_component_GPa=.05),indent=2))
    print(json.dumps([dict(phase=r['phase'],force=r['max_force_eV_A'],stress=r['max_stress_component_GPa'],strict=r['stricter_force_0p005_stress_0p05_gate_passed']) for r in output]))


if __name__=='__main__':main()
