"""Reconstruct signed energy/force derivatives at the specified charged beta endpoint."""
import io,json,subprocess,tempfile,zipfile,xml.etree.ElementTree as ET
from pathlib import Path,PurePosixPath
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from audit_beta_Li3N_terminal_20261115 import quantum
from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from neb_raw_identity_contract import paw_signature
from recorded_input_encoding_contract import require_recorded_LF_input
from collect_carbonate_NEB_terminal_v1 import ROOT,sha
CASE='beta_Li3N_initial_direction_probe_GPU_v1'
def main():
    package=ROOT/'deployment'/CASE;cfg=json.loads((package/'manifest.json').read_bytes());source=json.loads((ROOT/'results/beta_initial_direction_probe_GPU_v1_submission.json').read_bytes())
    assert sha((package/'manifest.json').read_bytes())==source['package_manifest_sha256']
    for name,digest in cfg['files'].items():assert sha((package/name).read_bytes())==digest
    old_audit=ROOT/'results/beta_Li3N_NEB_raw_20261115/independent_path_raw_audit.json';assert sha(old_audit.read_bytes())==cfg['source_audit_sha256']
    images=read(package/'source_climb.traj',format='traj',index='-7:');base=images[0]
    delta=find_mic(images[1].positions-base.positions,base.cell,pbc=True)[0];direction=delta/np.linalg.norm(delta)
    assert np.allclose(direction,json.loads((package/'direction.json').read_bytes()),atol=1e-12,rtol=0) and abs(np.linalg.norm(direction)-1)<1e-12
    signature=paw_signature((package/'source_initial_vasprun.xml').read_bytes());geometry_equal(base,read(package/'source_initial_vasprun.xml',format='vasp-xml'))
    out=ROOT/'results/beta_direction_probe_raw_20261117';out.mkdir(exist_ok=True);rows=[]
    scheduler=subprocess.check_output(['ssh','battery-server','sacct -X -j 196888 -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList'],text=True)
    for index,job in enumerate((196889,196890,196892,196893,196888)):
        expected=f'196888_{index}|{job}|COMPLETED|0:0|';matches=[x for x in scheduler.splitlines() if x.startswith(expected)];assert len(matches)==1 and matches[0].split('|')[4] in source['eligible_nodes']
        for suffix in ('json','zip'):
            target=out/f'job{job}.{suffix}'
            if not target.exists():subprocess.run(['scp',f'battery-server:<HPC_ROOT>/sei_inverse_design/bundles/{CASE}/{target.name}',str(target)],check=True)
        receipt=json.loads((out/f'job{job}.json').read_bytes());archive=out/f'job{job}.zip';entry=cfg['materials'][index]
        assert receipt['source_job']==job and receipt['array_job']==196888 and receipt['index']==index and receipt['worker_exit_code']==0 and not receipt['scientific_admission']
        assert archive.stat().st_size==receipt['bytes'] and sha(archive.read_bytes())==receipt['sha256']
        prescribed=read(package/entry['POSCAR'],format='vasp');geometry_equal(prescribed,base.copy()) if entry['amplitude_A']==0 else None
        assert prescribed.get_chemical_symbols()==base.get_chemical_symbols() and np.allclose(prescribed.cell.array,base.cell.array,atol=1e-8,rtol=0)
        displacement=find_mic(prescribed.positions-base.positions,base.cell,pbc=True)[0]
        assert np.max(abs(displacement-entry['amplitude_A']*direction))<1e-7
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
            names=z.namelist();assert len(names)==len(set(names)) and not any(PurePosixPath(n).is_absolute() or '..' in PurePosixPath(n).parts or PurePosixPath(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} for n in names)
            assert z.read(f'deployment/{CASE}/manifest.json')==(package/'manifest.json').read_bytes()
            for name,digest in cfg['files'].items():assert sha(z.read(f'deployment/{CASE}/'+name))==digest
            assert z.read('scripts/archive_beta_direction_probe_v1.py')==(ROOT/'scripts/archive_beta_direction_probe_v1.py').read_bytes()
            prefix=f"campaigns/{CASE}/{entry['case']}/job_{job}/";leaf=prefix+'static/';assert z.read(prefix+'executed_driver.py')==(package/'run.py').read_bytes()
            encoding=json.loads(z.read(leaf+'input_text_encoding.json'))
            for name in ('POSCAR','INCAR','KPOINTS'):
                frozen=(package/entry['case']/name).read_bytes();require_recorded_LF_input(name,frozen,z.read(leaf+name),sha(frozen),encoding);(Path(tmp)/name).write_bytes(z.read(leaf+name))
            for name in ('vasprun.xml','CONTCAR','OUTCAR','vasp.stdout'):(Path(tmp)/name).write_bytes(z.read(leaf+name))
            atoms,q,xml_sha=quantum(Path(tmp),True,signature,nelect=110,atom_count=31,mesh=(7,7,7));geometry_equal(atoms,prescribed)
            backend=json.loads(z.read(leaf+'GPU_backend.json'));assert backend['Slurm_job_id']==str(job) and backend['binary_sha256']==cfg['binary_sha256'] and not backend['CPU_fallback_allowed'] and backend['CUDA_VISIBLE_DEVICES']
            projection=float(np.sum(q['forces_eV_A']*direction));saved=json.loads(z.read(prefix+'result.json'))
            assert saved['entry']==entry and saved['XML_sha256']==xml_sha and abs(saved['energy_eV']-q['energy_eV'])<1e-12 and abs(saved['force_projection_eV_A']-projection)<1e-12
            tree=ET.fromstring((Path(tmp)/'vasprun.xml').read_bytes());free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
            rows.append(dict(source_job=job,amplitude_A=entry['amplitude_A'],energy_eV=q['energy_eV'],free_energy_eV=free,force_projection_eV_A=projection,max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),XML_sha256=xml_sha,archive_sha256=receipt['sha256'],scheduler_row=matches[0]))
    lookup={r['amplitude_A']:r for r in rows};derivatives=[]
    for h in (.001,.002):
        plus,minus,zero=lookup[h],lookup[-h],lookup[0.]
        difference=plus['free_energy_eV']+minus['free_energy_eV']-2*zero['free_energy_eV']
        gradient=(plus['free_energy_eV']-minus['free_energy_eV'])/(2*h)
        derivatives.append(dict(amplitude_A=h,symmetric_second_free_energy_difference_eV=difference,energy_curvature_eV_A2=difference/h**2,force_curvature_eV_A2=-(plus['force_projection_eV_A']-minus['force_projection_eV_A'])/(2*h),central_energy_gradient_eV_A=gradient,negative_reference_force_projection_eV_A=-zero['force_projection_eV_A'],gradient_force_difference_eV_A=gradient+zero['force_projection_eV_A']))
    report=dict(source_path_job=195919,source_initial_direction_only=True,raw_calls=rows,derivatives=derivatives,full_endpoint_Hessian_verified=False,full_bulk_phase_instability_claimed=False,assigned_forward_barrier_eV=None,assigned_reverse_barrier_eV=None,ionic_conductivity_S_cm=None,analyzer_sha256=sha(Path(__file__).read_bytes()))
    (out/'raw_directional_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(reference_max_force=lookup[0.]['max_force_eV_A'],derivatives=derivatives)))
if __name__=='__main__':main()
