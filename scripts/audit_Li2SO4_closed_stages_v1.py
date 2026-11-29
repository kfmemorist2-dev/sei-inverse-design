"""Reaudit sulfate's closed scans and restart seed; never certify a partial parent."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from crystal_level1_contract import gamma_mesh,static_difference
from gamma_mesh_contract import unshifted_gamma_mesh
from audit_oxalate_chunked_Level1_v1 import geometry_difference

ROOT=Path(__file__).resolve().parents[1]
CASE='Li2SO4_COD1010467'
def sha(data):return hashlib.sha256(data).hexdigest()

def audit(receipt_path):
    receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file'];package=ROOT/'deployment/crystal_cohort_level1_GPU_v1'
    config=json.loads((package/'manifest.json').read_bytes());entry=next(v for v in config['materials'] if v['case']==CASE)
    if receipt['case']!=CASE or receipt['source_job']!=195006 or not receipt['closed_stages_only_snapshot'] or receipt['case_closed'] or receipt['licensed_payload_included'] or archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Actual source closed-stage receipt differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Original cohort frozen source differs')
    source=read(package/entry['POSCAR'],format='vasp');counts=Counter(source.get_chemical_symbols())
    if counts!={'Li':8,'S':4,'O':16} or entry['atoms']!=28 or entry['NELECT']!=144:raise ValueError('Actual sulfate28atom/144electron source differs')
    signature=[dict(atomspertype=counts[e],element=e,valence=p['ZVAL'],pseudopotential=p['TITEL']) for e,p in zip(entry['species_order'],entry['PAW_metadata'])]
    prefix=f'campaigns/crystal_level1_GPU_v1/{CASE}/job_195006/';actual={};checks=[];prior_seed=(package/entry['POSCAR']).read_bytes()
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        if len(names)!=receipt['files'] or len(set(names))!=len(names) or any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in names):raise ValueError('Unexpected public source-stage members')
        state=json.loads(z.read(prefix+'status.json'));points=json.loads(z.read(prefix+'partial_result.json'))['points']
        if state['source']!=entry or state['Slurm_job']!='195006' or state['CPU_scientific_fallback'] or state['package_manifest_sha256']!=sha((package/'manifest.json').read_bytes()) or json.loads(z.read(prefix+'frozen_manifest.json'))!=config or z.read(prefix+'executed_driver.py')!=(package/'run_crystal_cohort_level1_GPU_v1.py').read_bytes():raise ValueError('Actual original GPU source lineage differs')
        labels=[v['label'] for v in points];scans=[p for p in points if p['label'].startswith(('cut','kspacing_'))];relaxations=[p for p in points if p['label'].startswith('relax')]
        if len(labels)!=len(set(labels)) or not scans or not relaxations or labels!=[p['label'] for p in scans+relaxations] or [p['label'] for p in relaxations]!=['relax'+str(i) for i in range(1,len(relaxations)+1)] or len(relaxations)>2:raise ValueError('Sequential original closed-stage history required')
        for saved in points:
            label=saved['label'];stage=prefix+label+'/';relax=label.startswith('relax')
            with tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(stage+name))
                xml=(leaf/'vasprun.xml').read_bytes();tree=ET.fromstring(xml);inc=Incar.from_file(leaf/'INCAR')
                if sha(xml)!=saved['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=saved['CONTCAR_sha256']:raise ValueError('Actual closed sulfate output fingerprint differs')
                expected_position=prior_seed if relax else (package/entry['POSCAR']).read_bytes()
                if (leaf/'POSCAR').read_bytes()!=expected_position.replace(b'\r\n',b'\n'):raise ValueError('Actual original source/restart input chain differs')
                require_same_paw(xml,signature);require_normal_gpu_termination(z.read(stage+'OUTCAR'),z.read(stage+'vasp.stdout'))
                backend=json.loads(z.read(stage+'GPU_backend.json'))
                if backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['Slurm_job_id']!='195006' or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual original approved GPU execution differs')
                def parameter(key):
                    item=tree.find("parameters//i[@name='"+key+"']")
                    if item is None:raise ValueError('Missing actual sulfate parameter '+key)
                    return item.text.strip()
                branch=dict(IBRION=2 if relax else -1,ISIF=3 if relax else 2,NSW=240 if relax else 0,ISPIN=1,ISYM=2,NELM=160,ISMEAR=0)
                if any(inc[k]!=v or int(parameter(k))!=v for k,v in branch.items()):raise ValueError('Actual sulfate branch differs')
                if inc['ENCUT']!=saved['ENCUT_eV'] or float(parameter('ENMAX'))!=saved['ENCUT_eV'] or inc['EDIFF']!=1e-8 or float(parameter('EDIFF'))!=1e-8 or inc['EDIFFG']!=-.003 or float(parameter('EDIFFG'))!=-.003 or inc['POTIM']!=.2 or float(parameter('POTIM'))!=.2:raise ValueError('Original sulfate precision differs')
                if str(inc['GGA']).upper()!='PE' or parameter('GGA').upper()!='PE' or inc['SIGMA']!=.05 or float(parameter('SIGMA'))!=.05 or inc['LREAL'] is not False or not inc['LASPH'] or not inc['ADDGRID'] or str(inc['PREC']).lower()!='accurate':raise ValueError('Original scalar PBE/grid precision differs')
                for key in ['LDAU','LSORBIT','LHFCALC','LNONCOLLINEAR']:
                    if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian differs')
                mesh=unshifted_gamma_mesh((leaf/'KPOINTS').read_text())
                if mesh!=saved['kmesh'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=mesh:raise ValueError('Actual sulfate mesh differs')
                iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
                if not iterations or any(not 0<n<160 for n in iterations):raise ValueError('Unclosed original SCF')
                q=charge_and_result(leaf)
                if q['charge_e']!=0 or q['NELECT']!=144 or q['forces_eV_A'].shape!=(28,3):raise ValueError('Actual sulfate quantum model differs')
                force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=q['stress_VASP_kbar']*.1
                if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or abs(force-saved['max_force_eV_A'])>1e-7 or abs(q['energy_eV']-saved['energy_eV'])>1e-7 or not np.allclose(stress,saved['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Actual sulfate derivatives differ')
                free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
                if not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/28>.0001:raise ValueError('Sulfate energy derivative semantics differ')
                evaluated=read(leaf/'vasprun.xml',format='vasp-xml');cont=read(leaf/'CONTCAR',format='vasp')
                if any(Counter(a.get_chemical_symbols())!=counts or a.get_chemical_symbols()!=source.get_chemical_symbols() or np.linalg.det(a.cell.array)<=0 for a in [evaluated,cont]):raise ValueError('Actual sulfate source composition/order/cell differs')
                difference=geometry_difference(evaluated,cont)
                if not relax and (difference is None or difference>1e-6 or geometry_difference(evaluated,read(leaf/'POSCAR',format='vasp')) is None or geometry_difference(evaluated,read(leaf/'POSCAR',format='vasp'))>1e-6):raise ValueError('Original scan geometry changed')
                actual[label]=dict(energy_eV=q['energy_eV'],stress_GPa=stress.tolist(),max_force_eV_A=force,ENCUT_eV=saved['ENCUT_eV'],kmesh=mesh)
                checks.append(dict(label=label,XML_sha256=sha(xml),CONTCAR_sha256=saved['CONTCAR_sha256'],normal_GPU_termination_verified=True,all_SCF_steps_verified=True,XML_CONTCAR_MIC_difference_A=difference,**actual[label]))
                if relax:prior_seed=(leaf/'CONTCAR').read_bytes()
        cuts=[v for v in scans if v['label'].startswith('cut')];ks=[v for v in scans if v['label'].startswith('kspacing_')]
        if [v['ENCUT_eV'] for v in cuts]!=config['cutoffs_eV'][:len(cuts)] or len(cuts)<2 or not ks:raise ValueError('Original adaptive scans incomplete')
        coarse=gamma_mesh(source.cell.array,.20)
        if any(v['kmesh']!=coarse for v in cuts):raise ValueError('Original cutoff scan mesh differs')
        for i in range(1,len(cuts)):
            cutoff=static_difference(actual[cuts[i-1]['label']],actual[cuts[i]['label']],28)
            if cutoff['accepted']!=(i==len(cuts)-1):raise ValueError('Original first-passing cutoff sequence differs')
        selected=cuts[-1]['ENCUT_eV'];previous=cuts[-1]['label']
        for i,row in enumerate(ks):
            if row['ENCUT_eV']!=selected or row['kmesh']!=gamma_mesh(source.cell.array,float(row['label'].split('_')[1])):raise ValueError('Original k refinement sequence differs')
            kpoint=static_difference(actual[previous],actual[row['label']],28)
            if kpoint['accepted']!=(i==len(ks)-1):raise ValueError('Original first-passing k sequence differs')
            previous=row['label']
        if any(v['ENCUT_eV']!=selected or v['kmesh']!=ks[-1]['kmesh'] for v in relaxations):raise ValueError('Relaxations changed converged cut/k')
        seed=Structure.from_str(prior_seed.decode(),fmt='poscar');distances=seed.distance_matrix.copy();np.fill_diagonal(distances,np.inf)
        if distances.min()<.6:raise ValueError('Unphysical overlap in actual closed sulfate restart seed')
    terminal=False
    if 'source_terminal_scheduler_proof' in receipt:
        proof_path=ROOT/receipt['source_terminal_scheduler_proof'];proof=json.loads(proof_path.read_bytes())
        if sha(proof_path.read_bytes())!=receipt['source_terminal_scheduler_proof_sha256'] or proof['source_actual_job']!=195006 or proof['source_accounting_record'][0]!='195006' or proof['source_accounting_record'][1].split()[0] not in {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}:raise ValueError('Actual source terminal scheduler proof differs')
        terminal=True
    return dict(case=CASE,source_actual_job=195006,source_snapshot_stage=state['stage'],source_archive_receipt=receipt,
                source_package_manifest_sha256=sha((package/'manifest.json').read_bytes()),actual_closed_stages_raw_audited=len(points),
                actual_closed_static_scan_count=len(scans),actual_closed_relaxation_count=len(relaxations),raw_checks=checks,
                selected_ENCUT_eV=selected,selected_kmesh=ks[-1]['kmesh'],inherited_initial_cutoff_control=cutoff,inherited_initial_kpoint_control=kpoint,
                source_case=entry,actual_XML_PAW_signature=signature,last_closed_seed_stage=relaxations[-1]['label'],
                restart_seed_CONTCAR_sha256=sha(prior_seed),last_closed_XML_sha256=relaxations[-1]['XML_sha256'],
                restart_seed_geometry_only=dict(volume_A3=seed.volume,minimum_pair_distance_A=float(distances.min()),atoms=28,NELECT=144),
                source_terminal_scheduler_state_independently_verified=terminal,raw_level1_parent_and_controls_audit_passed=False,
                seed_derivatives_not_assumed_evaluated_at_CONTCAR=True,earlier_scans_recomputed=False,independent_restart_seed_only=True,
                elastic_tensor=None,ionic_conductivity_S_cm=None,analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite prior evidence')
    result=audit(args.receipt);args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2),encoding='utf-8');args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(closed_stages=result['actual_closed_stages_raw_audited'],selected_cutoff_eV=result['selected_ENCUT_eV'],selected_kmesh=result['selected_kmesh'],restart_seed_stage=result['last_closed_seed_stage'],parent_admitted=False)))
