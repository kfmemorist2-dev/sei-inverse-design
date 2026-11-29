"""Materialize an actually audited carbonate pair and queue its original-parent GPU pilot."""
from pathlib import Path
import hashlib
import json
import subprocess
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    audit_path=ROOT/json.loads((ROOT/'config/job_registry.json').read_text())['remaining_transport_latest_endpoint_audit'];data=json.loads(audit_path.read_text())
    source=json.loads((ROOT/'campaigns/remaining_transport_classes_v1/manifest.json').read_text());meta=next(r for r in source['cases'] if r['case']=='Li2CO3_class2')
    canonical=next(r for r in source['cases'] if r['case']=='Li2CO3_class0')
    for key in ['phase','atoms','charge_e','NELECT','ENCUT_eV','kmesh','vacancy_site_in_perfect','parent_archive']:
        if meta[key]!=canonical[key]:raise ValueError('Canonical initial physical scope differs')
    for name in ['perfect_reference_POSCAR','initial/INCAR','initial/KPOINTS','initial/POSCAR']:
        if meta['files'][name]!=canonical['files'][name] or sha(ROOT/'campaigns/remaining_transport_classes_v1'/meta['case']/name)!=meta['files'][name]:raise ValueError('Canonical initial input is not exactly identical')
    package=ROOT/'deployment/carbonate_class2_NEB_GPU_v1';package.mkdir(exist_ok=False);rows={};atoms=[]
    for label in ['initial','final']:
        row=next(r for r in data['closed_endpoints'] if r['case']==('Li2CO3_class0' if label=='initial' else meta['case']) and r['endpoint']==label)
        if not row['endpoint_accepted'] or row['max_force_eV_A']>.025 or row['charge_e']!=-1 or row['NELECT']!=446:raise ValueError('Actual carbonate endpoint gate failed')
        path=ROOT/'results/server_bundles'/row['raw_archive']['file']
        if sha(path)!=row['raw_archive']['sha256']:raise ValueError('Raw endpoint archive differs')
        leaf=package/label;leaf.mkdir()
        with zipfile.ZipFile(path) as z:
            for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml','completed.json','result.json','paw_metadata.json','GPU_backend.json']:
                (leaf/name).write_bytes(z.read(row['source_directory']+'/'+name))
        if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Admitted output binding differs')
        a=read(leaf/'vasprun.xml',format='vasp-xml');b=read(leaf/'CONTCAR',format='vasp');_,distance=find_mic(a.positions-b.positions,a.cell,pbc=True)
        if max(distance)>1e-5 or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):raise ValueError('Force geometry differs')
        if len(a)!=95 or a.get_chemical_symbols()!=b.get_chemical_symbols():raise ValueError('Actual carbonate composition differs')
        rows[label]=dict(row,reused_exact_canonical_output=(label=='initial'),target_case=meta['case'],independent_new_DFT_label=False if label=='initial' else True);atoms.append(a)
    a,b=atoms
    if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):raise ValueError('Pair order/cell mismatch')
    if rows['initial']['PAW_metadata']!=rows['final']['PAW_metadata']:raise ValueError('Pair PAW differs')
    for name in ['INCAR','KPOINTS']:
        if (package/'initial'/name).read_bytes()!=(package/'final'/name).read_bytes():raise ValueError('Endpoint quantum settings differ')
    delta,distances=find_mic(b.positions-a.positions,a.cell,pbc=True)
    moving=meta['final_vacancy_site_in_perfect']-int(meta['final_vacancy_site_in_perfect']>meta['vacancy_site_in_perfect'])
    intended=-np.asarray(meta['representative']['displacement_A']);error=float(np.linalg.norm(delta[moving]-intended))
    if error>.5:raise ValueError('Actual moving-ion image differs materially from requested hop')
    report=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=rows,signed_final_minus_initial_eV=rows['final']['energy_eV']-rows['initial']['energy_eV'],
        equal_endpoint_energies_assumed=False,moving_atom_index=moving,moving_atom_MIC_displacement_A=delta[moving].tolist(),
        moving_direction_difference_from_pristine_hop_A=error,source_endpoint_audit_sha256=sha(audit_path),
        source_parent_scope='original ordered carbonate fixed supercell, not later strict neutral continuation',
        initial_interpolation='IDPP',intermediate_images=5,endpoint_force_limit_eV_A=.025,climbing_force_limit_eV_A=.04,
        complete_migration_network=False,ionic_conductivity_S_cm=None,production_transport_admitted=False)
    (package/'audit.json').write_text(json.dumps(report,indent=2));(package/'manifest.json').write_text(json.dumps(dict(case='Li2CO3_class2_VLi_minus1',
        files={str(p.relative_to(package)).replace('\\','/'):sha(p) for p in package.rglob('*') if p.is_file()}),indent=2))
    remote='<HPC_ROOT>/sei_inverse_design';subprocess.run(['scp','-r',str(package),'battery-server:'+remote+'/deployment/'],check=True)
    alias=ROOT/'scripts/run_carbonate_class2_NEB_GPU_v1.py'
    expected=(ROOT/'scripts/run_charged_NEB_from_pair.py').read_bytes().replace(b'\r\n',b'\n').replace(b'Li2CO3_class0',b'Li2CO3_class2').replace(b'carbonate_class0',b'carbonate_class2')
    if alias.read_bytes()!=expected:raise ValueError('Case-specific frozen driver differs')
    subprocess.run(['scp',str(alias),'battery-server:'+remote+'/scripts/'],check=True)
    subprocess.run(['scp',str(ROOT/'scripts/carbonate_class2_NEB_GPU.sbatch'),'battery-server:'+remote+'/scripts/'],check=True)
    job=int(subprocess.check_output(['ssh','battery-server','sbatch --parsable '+remote+'/scripts/carbonate_class2_NEB_GPU.sbatch'],text=True).strip().split(';')[0])
    (ROOT/'results/carbonate_class2_NEB_GPU_submission.json').write_text(json.dumps(dict(job=job,manifest_sha256=sha(package/'manifest.json'),worker_sha256=sha(alias),
        source_pair_audit_sha256=sha(package/'audit.json'),GPU_required=True,CPU_fallback=False),indent=2))
    print(json.dumps(dict(job=job,atoms=95,NELECT=446,ENCUT_eV=1050,kmesh=meta['kmesh'],signed_endpoint_difference_eV=report['signed_final_minus_initial_eV'],moving_direction_difference_A=error)))

if __name__=='__main__':main()
