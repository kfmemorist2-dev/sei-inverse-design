"""Slurm-only raw audit and full-24-point finite-strain tensor reconstruction."""
from pathlib import Path
import hashlib
import argparse
import json
import os
import sys
import numpy as np
from ase.io import read

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Allocated Slurm analysis required')
    parser=argparse.ArgumentParser();parser.add_argument('--case',choices=['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1'],required=True);args=parser.parse_args()
    package=ROOT/'deployment'/args.case;config=json.loads((package/'manifest.json').read_text())
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen helper/input changed')
    sys.path.insert(0,str(package));sys.path.insert(1,str(ROOT/'scripts'))
    from finite_strain_DFT_contract import fit
    from queue_dedicated_DFT_parity import charge_and_result
    campaign=ROOT/'campaigns'/config['case'];rows=[];missing=[];provenance=[]
    for point in config['points']:
        choices=list((campaign/f"point_{point['index']:02d}").glob('job_*/point_result.json'))
        if not choices:missing.append(point['index']);continue
        if len(choices)!=1:raise ValueError('Ambiguous repeated scientific strain point; require explicit review')
        result_path=choices[0];reported=json.loads(result_path.read_text());folder=result_path.parent/'relax'
        proof=json.loads((result_path.parent/'provenance.json').read_text())
        if reported['package_manifest_sha256']!=sha(package/'manifest.json') or proof['package_manifest_sha256']!=sha(package/'manifest.json'):raise ValueError('Executed point manifest differs')
        if proof['point']!=point or reported['index']!=point['index']:raise ValueError('Strain point identity differs')
        for name,source in [('POSCAR',point['POSCAR_file']),('INCAR','INCAR'),('KPOINTS','KPOINTS')]:
            if sha(folder/name)!=config['files'][source]:raise ValueError('Actual scientific input differs')
        if sha(folder/'vasprun.xml')!=reported['XML_sha256'] or sha(folder/'CONTCAR')!=reported['CONTCAR_sha256']:raise ValueError('Actual output/report binding differs')
        backend=json.loads((folder/'GPU_backend.json').read_text())
        if backend['binary_sha256']!=config['required_binary_sha256'] or backend['CPU_fallback_allowed']:raise ValueError('Actual GPU backend differs')
        if b'OpenACC runtime initialized' not in (folder/'vasp.stdout').read_bytes():raise ValueError('GPU runtime evidence absent')
        values={line.split('=',1)[0].strip().upper():line.split('=',1)[1].strip() for line in (folder/'INCAR').read_text().splitlines() if '=' in line}
        mesh=(folder/'KPOINTS').read_text().splitlines()
        if [int(values[k]) for k in ['IBRION','ISIF','ISPIN']]!=[2,2,1] or float(values['ENCUT'])!=config['ENCUT_eV'] or list(map(int,mesh[3].split()))!=config['kmesh'] or not mesh[2].strip().lower().startswith('g') or any(float(x) for x in mesh[4].split()):raise ValueError('Actual fixed-cell precision differs')
        quantum=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml');initial=read(folder/'POSCAR',format='vasp')
        if quantum['charge_e']!=0 or quantum['NELECT']!=config['NELECT'] or len(atoms)!=config['atoms'] or atoms.get_chemical_symbols()!=initial.get_chemical_symbols():raise ValueError('Actual neutral composition differs')
        if not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Imposed cell changed')
        stress=-quantum['stress_VASP_kbar']*.1;force=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max())
        if not np.isfinite(quantum['energy_eV']) or not np.allclose(stress,reported['Cauchy_tensile_GPa'],atol=1e-7,rtol=0) or abs(force-reported['max_force_eV_A'])>1e-7:raise ValueError('Actual derivative differs from reported sample')
        rows.append(dict(index=point['index'],deformation_gradient=point['deformation_gradient'],Cauchy_tensile_GPa=stress.tolist(),max_force_eV_A=force))
        provenance.append(dict(index=point['index'],XML_sha256=reported['XML_sha256'],CONTCAR_sha256=reported['CONTCAR_sha256'],PAW_sha256=proof['PAW_sha256'],all_SCF_steps_passed=True))
    if len({p['PAW_sha256'] for p in provenance})>1:raise ValueError('Strain points changed PAW bytes')
    tensor=fit(rows,config['force_limit_eV_A'],config['tensor_relative_range_limit'],config['tensor_asymmetry_limit_GPa'],config['B_G_range_limit']) if not missing else None
    output=campaign/'analysis'/('job_'+os.environ['SLURM_JOB_ID']);output.mkdir(parents=True,exist_ok=False)
    report=dict(case=config['case'],method=config['method'],package_manifest_sha256=sha(package/'manifest.json'),
        missing_points=missing,actual_raw_samples=rows,raw_provenance=provenance,tensor=tensor,
        full_24_points_closed=not missing,accepted=bool(tensor and tensor['accepted']),
        native_IBRION6_result=False,original_failed_native_job_preserved=config['native_failure_job'],
        changed_ENCUT_or_kmesh=False,parent_relaxation_repeated=False,production_MD_admitted=False,
        ionic_conductivity_S_cm=None,fracture_toughness=None)
    (output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    temporary=output/'report.json.tmp';temporary.write_text(json.dumps(report,indent=2,allow_nan=False));temporary.replace(output/'report.json')
    print(json.dumps(dict(output=str(output),missing=missing,accepted=report['accepted'])))


if __name__=='__main__':main()
