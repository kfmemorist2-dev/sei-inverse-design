"""Audit all closed GPU scan outputs before reporting the actual mode curvature."""
from pathlib import Path
import hashlib
import json
import os
import sys
import numpy as np
from ase.io import read
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from queue_dedicated_DFT_parity import charge_and_result

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Allocated analysis node required')
    package=ROOT/'deployment/alpha_Li3N_softmode_GPU_v1';config=json.loads((package/'manifest.json').read_text())
    campaign=ROOT/'campaigns'/config['case'];out=campaign/'analysis'/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(parents=True,exist_ok=False)
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    rows=[];failures=[];paws=[]
    for point in config['points']:
        try:
            jobs=sorted((campaign/f"point_{point['index']:02d}").glob('job_*'))
            closed=[p for p in jobs if (p/'point_result.json').exists() and json.loads((p/'status.json').read_text())['stage']=='softmode_static_complete']
            if len(closed)!=1:raise ValueError('Exactly one closed result required')
            work=closed[0];leaf=work/'static';saved=json.loads((work/'point_result.json').read_text());provenance=json.loads((work/'provenance.json').read_text())
            if provenance['package_manifest_sha256']!=sha(package/'manifest.json') or saved['XML_sha256']!=sha(leaf/'vasprun.xml'):raise ValueError('Raw fingerprint differs')
            if provenance['binary_sha256']!=config['required_binary_sha256']:raise ValueError('Actual executable differs')
            for name in ['INCAR','KPOINTS']:
                if (leaf/name).read_bytes()!=(package/name).read_bytes():raise ValueError('Executed input differs')
            if (leaf/'POSCAR').read_bytes()!=(package/point['POSCAR_file']).read_bytes():raise ValueError('Displacement differs')
            actual=charge_and_result(leaf);atoms=read(leaf/'vasprun.xml',format='vasp-xml');initial=read(package/point['POSCAR_file'],format='vasp')
            if actual['charge_e']!=0 or actual['NELECT']!=14 or len(atoms)!=4:raise ValueError('Actual quantum state differs')
            delta=atoms.get_scaled_positions(wrap=False)-initial.get_scaled_positions(wrap=False);delta-=np.rint(delta)
            if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(delta@initial.cell.array,0,atol=1e-7,rtol=0) or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Static geometry differs')
            if b'OpenACC runtime initialized' not in (leaf/'vasp.stdout').read_bytes():raise ValueError('No actual GPU runtime proof')
            q=float(np.sum(actual['forces_eV_A']*np.asarray(config['direction_max_atom_normalized'])))
            if abs(q-saved['projected_force_eV_A'])>1e-8 or abs(actual['energy_eV']-saved['energy_eV'])>1e-8:raise ValueError('Reported scalar differs')
            paws.append(provenance['PAW_sha256'])
            rows.append(dict(index=point['index'],amplitude_A=point['max_atom_displacement_signed_A'],energy_eV=actual['energy_eV'],projected_force_eV_A=q,XML_sha256=saved['XML_sha256']))
        except Exception as exc:failures.append(dict(index=point['index'],error=str(exc)))
    if paws and len(set(paws))!=1:failures.append(dict(error='PAWs differ across scan'))
    pairs=[]
    if not failures:
        by_a={r['amplitude_A']:r for r in rows};zero=by_a[0.]
        for a in [.01,.03]:
            minus,plus=by_a[-a],by_a[a]
            pairs.append(dict(amplitude_A=a,minus_delta_E_eV=minus['energy_eV']-zero['energy_eV'],plus_delta_E_eV=plus['energy_eV']-zero['energy_eV'],
                energy_central_curvature_eV_A2=(plus['energy_eV']+minus['energy_eV']-2*zero['energy_eV'])/a**2,
                force_central_curvature_eV_A2=-(plus['projected_force_eV_A']-minus['projected_force_eV_A'])/(2*a),
                energy_odd_component_eV=(plus['energy_eV']-minus['energy_eV'])/2))
    report=dict(raw_scan_audit_passed=not failures,rows=rows,pairs=pairs,failures=failures,source_mode_THz=config['imaginary_frequency_THz'],
        relaxed_distorted_phase_admitted=False,full_phonon_stability_verified=False,
        interpretation='Curvatures are derivatives with respect to the maximum-atom-normalized displacement amplitude. Negative energy and force curvature corroborate this Gamma buckling direction only; a new relaxed phase requires separate computation.')
    (out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False));print(json.dumps(report))
    if failures:raise ValueError('Incomplete or inconsistent raw scan')

if __name__=='__main__':main()
