"""Raw audit of five LiOH soft-mode Green-strain points; no full elastic admission."""
from pathlib import Path
import argparse, hashlib, json, re, sys, tempfile, zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from neb_raw_identity_contract import require_same_paw, require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff
from native_elastic_contract import read_native_tensor
from recorded_input_encoding_contract import require_recorded_LF_input
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import cauchy_to_second_piola
CASE='LiOH_soft_strain_GPU_v1'

def sha(data):return hashlib.sha256(data).hexdigest()

def source_preflight():
    package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();config=json.loads(payload)
    submitted=json.loads((ROOT/'results/LiOH_soft_point_archive_submissions_v1.json').read_bytes())
    source=json.loads((ROOT/'results/LiOH_soft_strain_GPU_submission_v1.json').read_bytes())
    if sha(payload)!=submitted['package_manifest_sha256'] or submitted['source_array_job']!=int(source['Slurm_array_job']):raise ValueError('Submitted source/package changed')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen source changed')
    parent=read(package/'parent_POSCAR',format='vasp')
    audit_path=ROOT/'results/Level1_parent_native_raw_audits/LiOH_COD9008958_job195142/analysis.json'
    native=json.loads(audit_path.read_bytes())
    if sha(audit_path.read_bytes())!=config['source_raw_audit_sha256'] or not native['raw_native_outputs_verified'] or native['numerical_elastic_QA_passed']:raise ValueError('Expected raw-verified rejected native source required')
    receipt=native['source_archive_receipt'];archive=ROOT/receipt['local_file']
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Native source archive transfer differs')
    prefix='campaigns/Level1_parent_native_elastic_GPU_v1/LiOH_COD9008958/job_195142/'
    with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
        if z.read(prefix+'base0075/POSCAR')!=(package/'parent_POSCAR').read_bytes():raise ValueError('Soft-strain parent is not original native undeformed parent')
        proof=next(r for r in native['raw_evidence'] if r['label']=='base0075')
        outcar=z.read(prefix+'base0075/OUTCAR')
        if sha(outcar)!=proof['OUTCAR_sha256']:raise ValueError('Source native OUTCAR binding differs')
        path=Path(tmp)/'OUTCAR';path.write_bytes(outcar);tensor=read_native_tensor(path)
        values,vectors=np.linalg.eigh((tensor+tensor.T)/2)
        direction=np.asarray(config['engineering_strain_direction'])
        if abs(values[0]-config['source_native_tensor_minimum_eigenvalue_GPa'])>1e-10 or abs(float(direction@vectors[:,0]))<1-1e-10:raise ValueError('Prescribed direction is not original negative mode')
        native_prov=json.loads(z.read(prefix+'provenance.json'));config['source_actual_PAW_sha256']=native_prov['actual_PAW_sha256']
    if sha((package/'parent_POSCAR').read_bytes())!=config['source_parent_CONTCAR_sha256'] or direction.shape!=(6,) or abs(np.linalg.norm(direction)-1)>1e-12:raise ValueError('Parent/direction differs')
    if [p['amplitude'] for p in config['points']]!=[-.01,-.005,0,.005,.01]:raise ValueError('Five symmetric amplitudes required')
    for point in config['points']:
        initial=read(package/point['POSCAR_file'],format='vasp');f=np.asarray(point['deformation_gradient']);green=(f.T@f-np.eye(3))/2
        e=point['amplitude']*direction;expected=np.array([[e[0],e[5]/2,e[4]/2],[e[5]/2,e[1],e[3]/2],[e[4]/2,e[3]/2,e[2]]])
        if not np.allclose(green,expected,atol=1e-12,rtol=0) or not np.allclose(green,point['Green_Lagrange_strain'],atol=1e-12,rtol=0) or np.linalg.det(f)<=0:raise ValueError('Green/engineering shear deformation differs')
        if initial.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0) or not np.allclose(initial.get_scaled_positions(wrap=False),parent.get_scaled_positions(wrap=False),atol=1e-8,rtol=0):raise ValueError('Prescribed affine seed differs')
    return package,config,dict(Slurm_array_job=submitted['source_array_job']),parent

def audit_point(receipt_path,package,config,submission):
    r=json.loads(receipt_path.read_bytes());index=r['index'];job=r['source_job']
    if r['case']!=CASE or index not in range(5) or r['source_array_job']!=submission['Slurm_array_job'] or r['source_alias']!=f'{submission["Slurm_array_job"]}_{index}':
        raise ValueError('Refined point source identity differs')
    if r['source_scheduler_state']!='COMPLETED' or not r['transfer_SHA_and_length_verified'] or r['licensed_payload_included']:
        raise ValueError('Refined source is not a transferred successful terminal case')
    archive=ROOT/r['local_file'];manifest=(package/'manifest.json').read_bytes();prefix=f'campaigns/{CASE}/point_{index:02d}/job_{job}/'
    if archive.stat().st_size!=r['bytes'] or sha(archive.read_bytes())!=r['sha256'] or r['package_manifest_sha256']!=sha(manifest) or r['source_work']!=prefix.rstrip('/'):
        raise ValueError('Refined archive length/SHA/path/package differs')
    point=config['points'][index]
    with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
        if len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','CHG','CHGCAR','WAVECAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):
            raise ValueError('Unexpected public archive members')
        if z.read('frozen_manifest.json')!=manifest or z.read(prefix+'executed_driver.py')!=(package/'run_LiOH_soft_strain_GPU_v1.py').read_bytes():
            raise ValueError('Actual frozen execution differs')
        scheduler=z.read('source_scheduler_scontrol.txt').decode()
        for key,value in [('JobId',job),('ArrayJobId',submission['Slurm_array_job']),('ArrayTaskId',index),('JobState','COMPLETED')]:
            if not re.search(r'(?:^|\s)'+key+'='+str(value)+r'(?:\s|$)',scheduler):raise ValueError('Actual scheduler source differs')
        state=json.loads(z.read(prefix+'status.json'));provenance=json.loads(z.read(prefix+'provenance.json'));saved=json.loads(z.read(prefix+'point_result.json'))
        backend=json.loads(z.read(prefix+'relax/GPU_backend.json'))
        if state['stage']!='strain_point_complete' or state['point']!=index or state['Slurm_job']!=str(job) or state['CPU_fallback_allowed']:
            raise ValueError('Actual closed state differs')
        if provenance['point']!=point or provenance['package_manifest_sha256']!=sha(manifest) or provenance['binary_sha256']!=config['required_binary_sha256'] or provenance['hostname']!=state['hostname']:
            raise ValueError('Actual refinement provenance differs')
        if not re.search(r'(?:^|\s)NodeList='+re.escape(state['hostname'])+r'(?:\s|$)',scheduler):raise ValueError('Actual scheduler host differs')
        if backend['binary_sha256']!=config['required_binary_sha256'] or backend['Slurm_job_id']!=str(job) or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:
            raise ValueError('Actual approved Slurm GPU backend differs')
        leaf=Path(tmp)
        for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(prefix+'relax/'+name))
        encoding=json.loads(z.read(prefix+'relax/input_text_encoding.json'))
        for name,source in [('POSCAR',point['POSCAR_file']),('INCAR','INCAR'),('KPOINTS','KPOINTS')]:
            require_recorded_LF_input(name,(package/source).read_bytes(),(leaf/name).read_bytes(),config['files'][source],encoding)
        xml=(leaf/'vasprun.xml').read_bytes();cont=(leaf/'CONTCAR').read_bytes()
        if sha(xml)!=saved['XML_sha256'] or sha(cont)!=saved['CONTCAR_sha256'] or saved['index']!=index or not saved['point_force_accepted'] or saved['package_manifest_sha256']!=sha(manifest):
            raise ValueError('Refined raw/result binding differs')
        signature=[dict(atomspertype=n,element=e,valence=v,pseudopotential=p['titel']) for n,e,v,p in zip([2,2,2],['Li','H','O'],[3.,1.,6.],config['expected_PAW_metadata'])]
        require_same_paw(xml,signature);require_normal_gpu_termination(z.read(prefix+'relax/OUTCAR'),z.read(prefix+'relax/vasp.stdout'))
        q=charge_and_result(leaf);tree=ET.fromstring(xml)
        def parameter(k):
            item=tree.find("parameters//i[@name='"+k+"']")
            if item is None:raise ValueError('Missing actual XML parameter '+k)
            return item.text.strip()
        inc=Incar.from_file(package/'INCAR')
        for key in ['IBRION','ISIF','ISPIN','ISYM','NSW','NELM']:
            if int(parameter(key))!=inc[key]:raise ValueError('Actual refined branch differs: '+key)
        for key,value in [('ENMAX',950),('EDIFFG',-.0001),('POTIM',.2)]:
            if float(parameter(key))!=value:raise ValueError('Actual refined precision differs: '+key)
        precision=require_actual_ediff(z.read(prefix+'relax/OUTCAR'),1e-9,parameter('EDIFF'))
        if parameter('GGA').upper()!='PE' or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[12,12,10] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[12,12,10]:raise ValueError('Actual cut/k/PBE differs')
        for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
            if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian differs')
        iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
        if not iterations or any(n<=0 or n>=160 for n in iterations):raise ValueError('Unclosed refined SCF')
        if q['charge_e']!=0 or q['NELECT']!=20 or len(q['forces_eV_A'])!=6 or saved['charge_e']!=0 or saved['NELECT']!=20:raise ValueError('Actual neutral refined model differs')
        initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');final=read(leaf/'CONTCAR',format='vasp')
        parent=read(package/'parent_POSCAR',format='vasp');f=np.asarray(point['deformation_gradient'])
        if initial.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0):raise ValueError('Refined seed prescribed strain differs')
        for atoms in [actual,final]:
            if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Fixed strain changed during relaxation')
        _,distance=find_mic(final.positions-actual.positions,actual.cell,pbc=True)
        if max(distance)>1e-6:raise ValueError('Refined final XML/CONTCAR geometry differs')
        force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());sigma=-np.asarray(q['stress_VASP_kbar'])*.1
        if not np.isfinite(sigma).all() or not np.isfinite(force) or force>.0001 or force!=saved['max_force_eV_A'] or sigma.tolist()!=saved['Cauchy_tensile_GPa'] or saved['deformation_gradient']!=point['deformation_gradient'] or abs(q['energy_eV']-saved['energy_eV'])>1e-7:
            raise ValueError('Actual refined derivatives/strict force gate differ')
        if not np.isfinite(q['energy_eV']) or provenance['PAW_sha256']!=config['source_actual_PAW_sha256']:raise ValueError('Actual energy/PAW identity differs')
        row=dict(index=index,energy_eV=q['energy_eV'],amplitude=point['amplitude'],deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=force)
        proof=dict(index=index,source_job=job,source_alias=r['source_alias'],archive=r['local_file'],archive_sha256=r['sha256'],
                   XML_sha256=sha(xml),CONTCAR_sha256=sha(cont),PAW_sha256=provenance['PAW_sha256'],
                   max_force_eV_A=force,force_limit_eV_A=.0001,all_ionic_SCF_steps_verified=True,
                   normal_GPU_termination_verified=True,actual_closed_strained_seed_sha256=sha((leaf/'POSCAR').read_bytes()))
        proof['runtime_EDIFF_evidence']=precision
    return row,proof

def curvature_diagnostics(rows,direction,volume):
    by_amplitude={r['amplitude']:r for r in rows};direction=np.asarray(direction);curves=[]
    def generalized_stress(row):
        s=cauchy_to_second_piola(row['Cauchy_tensile_GPa'],row['deformation_gradient'])
        return float(np.array([s[0,0],s[1,1],s[2,2],s[1,2],s[0,2],s[0,1]])@direction)
    for h in [.005,.01]:
        minus,center,plus=[by_amplitude[a] for a in [-h,0,h]]
        curvature=(plus['energy_eV']+minus['energy_eV']-2*center['energy_eV'])/(volume*h*h)*160.21766208
        curves.append(dict(amplitude=h,energy_curvature_GPa=curvature,PK2_stress_slope_GPa=(generalized_stress(plus)-generalized_stress(minus))/(2*h),minus_energy_change_eV=minus['energy_eV']-center['energy_eV'],plus_energy_change_eV=plus['energy_eV']-center['energy_eV']))
    return curves

def audit(source_only=False):
    package,config,submission,parent=source_preflight()
    rows=[];proofs=[]
    if not source_only:
        for path in sorted((ROOT/'results/LiOH_soft_point_raw_evidence').glob('*/collection_receipt.json')):
            row,proof=audit_point(path,package,config,submission);rows.append(row);proofs.append(proof)
    if len({r['index'] for r in rows})!=len(rows):raise ValueError('Duplicate points require explicit attempt selection')
    missing=sorted(set(range(5))-{r['index'] for r in rows})
    curves=None
    if not missing:
        curves=curvature_diagnostics(rows,config['engineering_strain_direction'],parent.get_volume())
    return dict(case=CASE,source_only=source_only,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),native_source_archive_and_negative_mode_bound=True,prescribed_five_Green_strain_seeds_verified=True,points_raw_verified=len(rows),missing_indices=missing,actual_raw_samples=rows,raw_evidence=proofs,curvature_diagnostics=curves,elastic_properties_admitted=False,stable_phase_proven=False,full_Hessian_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,analyzer_sha256=sha(Path(__file__).read_bytes()))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source-only',action='store_true');p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise ValueError('Do not overwrite prior audit')
    report=audit(a.source_only);a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');a.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(a.output),source_only=a.source_only,points_raw_verified=report['points_raw_verified'],missing_indices=report['missing_indices'],elastic_properties_admitted=False)))
