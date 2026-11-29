"""Audit a closed stricter-parent GPU native tensor and directional sensitivity."""
from pathlib import Path
from collections import Counter
import argparse
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from native_elastic_contract import read_native_tensor,assess_tensor,native_workflow_from_incar_text
from queue_dedicated_DFT_parity import charge_and_result
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import vrh,directional_young
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--phase',required=True);parser.add_argument('--job',type=int,required=True)
    parser.add_argument('--scheduler-job',required=True);parser.add_argument('--manifest',required=True);parser.add_argument('--output');args=parser.parse_args()
    catalog=json.loads((ROOT/args.manifest).read_text())
    source=next(r for r in catalog['archives'] if r.get('kind')=='bulk_seed_GPU_continuation_completed_stages' and r['phase']==args.phase and f'job_{args.job}_' in r['file'])
    original=next(r for r in catalog['archives'] if r['phase']==args.phase and not r.get('kind'))
    for row in [source,original]:
        p=ROOT/'results/server_bundles'/row['file']
        if sha(p.read_bytes())!=row['sha256']:raise ValueError('Archive fingerprint differs')
    scheduler=subprocess.check_output(['ssh','battery-server','sacct -X -j '+args.scheduler_job+' --format=JobID,JobIDRaw,State,ExitCode,NodeList -n -P'],text=True).strip()
    entries=[line.split('|') for line in scheduler.splitlines() if line.strip()]
    actual=next((x for x in entries if x[0]==args.scheduler_job and x[1]==str(args.job)),None)
    if actual is None or actual[2:4]!=['COMPLETED','0:0']:raise ValueError('Expected actual scheduler alias/raw job identity and terminal success')
    host=actual[4];calibration_path=ROOT/f'results/native_GPU_elastic_main_{host}_v1/analysis.json';calibration=json.loads(calibration_path.read_text())
    if not calibration['accepted'] or not calibration['full_native_PBE_workflow_verified'] or calibration['hostname']!=host:raise ValueError('Actual host not independently calibrated')
    prefix=f'campaigns/bulk_seed_relax_continuation_v1/{args.phase}/job_{args.job}/';tensors=[];evidence=[]
    with zipfile.ZipFile(ROOT/'results/server_bundles'/source['file']) as z,zipfile.ZipFile(ROOT/'results/server_bundles'/original['file']) as old,tempfile.TemporaryDirectory() as tmp:
        state=json.loads(z.read(prefix+'status.json'));result=json.loads(z.read(prefix+'result.json'))
        if state['stage']!='elastic_QA_complete' or not result['accepted'] or state['Slurm_job']!=str(args.job):raise ValueError('Not a closed native QA result')
        original_pos=old.read(f'campaigns/bulk_pilot_v1/{args.phase}/relax/CONTCAR')
        if state['source_CONTCAR_sha256']!=sha(original_pos):raise ValueError('Original parent lineage differs')
        final_stage=state.get('final_relaxation_stage','relax2');parent_payload=z.read(prefix+final_stage+'/CONTCAR')
        parent=Structure.from_str(parent_payload.decode(),fmt='poscar');folder=Path(tmp)/'parent';folder.mkdir()
        if Counter(site.specie.symbol for site in parent)!=Counter(site.specie.symbol for site in Structure.from_str(original_pos.decode(),fmt='poscar')):raise ValueError('Strict parent elemental composition differs')
        if state.get('continuation_source'):
            root='<HPC_ROOT>/sei_inverse_design/';continued=state['continuation_source']
            if not continued.startswith(root) or '..' in Path(continued).parts or final_stage!='relax1' or state.get('new_relaxation_stage_count')!=1:raise ValueError('Unexpected continued relaxation lineage')
            target=continued[len(root):];matched=[]
            for row in catalog['archives']:
                if row['phase']!=args.phase or row.get('kind')!='bulk_seed_GPU_continuation_completed_stages':continue
                path=ROOT/'results/server_bundles'/row['file']
                with zipfile.ZipFile(path) as previous:
                    if target in previous.namelist():
                        if sha(path.read_bytes())!=row['sha256']:raise ValueError('Continuation source archive differs')
                        matched.append(previous.read(target))
            if not matched or len({sha(p) for p in matched})!=1 or sha(matched[0])!=state['continuation_source_CONTCAR_sha256'] or z.read(prefix+'relax1/POSCAR')!=matched[0]:raise ValueError('Actual continued source geometry differs')
        else:
            if final_stage!='relax2' or z.read(prefix+'relax1/POSCAR')!=original_pos or z.read(prefix+'relax2/POSCAR')!=z.read(prefix+'relax1/CONTCAR'):raise ValueError('Strict two-stage relaxation lineage differs')
        (folder/'vasprun.xml').write_bytes(z.read(prefix+final_stage+'/vasprun.xml'));neutral=charge_and_result(folder)
        parent_tree=ET.parse(folder/'vasprun.xml').getroot();last=parent_tree.findall('calculation')[-1]
        basis=np.array([[float(v) for v in row.text.split()] for row in last.findall("structure/crystal/varray[@name='basis']/v")])
        positions=np.array([[float(v) for v in row.text.split()] for row in last.findall("structure/varray[@name='positions']/v")])
        difference=positions-parent.frac_coords;difference-=np.rint(difference)
        if not np.allclose(basis,parent.lattice.matrix,atol=1e-7,rtol=0) or np.max(np.linalg.norm(difference@basis,axis=1))>1e-5:raise ValueError('Parent XML/CONTCAR geometry differs')
        if neutral['charge_e']!=0 or len(neutral['forces_eV_A'])!=len(parent):raise ValueError('Neutral parent quantum state differs')
        force=float(np.linalg.norm(neutral['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(neutral['stress_VASP_kbar']))*.1)
        if force>.005 or stress>.05:raise ValueError('Stricter parent geometry failed')
        for index,potim in enumerate([.015,.0075]):
            stage='elastic'+str(index);leaf=Path(tmp)/stage;leaf.mkdir()
            for name in ['OUTCAR','vasprun.xml','INCAR']:(leaf/name).write_bytes(z.read(prefix+stage+'/'+name))
            text=(leaf/'INCAR').read_text();incar=Incar.from_file(leaf/'INCAR')
            if native_workflow_from_incar_text(text)!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE') or abs(incar['POTIM']-potim)>1e-12:raise ValueError('Native method differs')
            if z.read(prefix+stage+'/POSCAR')!=parent_payload:raise ValueError('Native tensor evaluated at a different parent')
            quantum=charge_and_result(leaf)
            if quantum['charge_e']!=0 or quantum['NELECT']!=neutral['NELECT'] or len(quantum['forces_eV_A'])!=len(parent):raise ValueError('Native quantum composition differs')
            tree=ET.parse(leaf/'vasprun.xml').getroot();iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
            if any(n==0 for n in iterations):raise ValueError('Unaccounted zero-SCF native calculation')
            backend=json.loads(z.read(prefix+stage+'/GPU_backend.json'))
            if backend['binary_sha256']!=calibration['binary_sha256'] or backend['CPU_fallback_allowed'] or backend['Slurm_job_id']!=str(args.job):raise ValueError('Actual GPU executable differs')
            if b'OpenACC runtime initialized' not in z.read(prefix+stage+'/vasp.stdout'):raise ValueError('No actual GPU runtime evidence')
            tensors.append(read_native_tensor(leaf/'OUTCAR'))
            imaginary=[float(v) for v in re.findall(r'f/i=\s*([\d.]+)\s*THz',(leaf/'OUTCAR').read_text(errors='replace'))]
            evidence.append(dict(stage=stage,XML_sha256=sha((leaf/'vasprun.xml').read_bytes()),OUTCAR_sha256=sha((leaf/'OUTCAR').read_bytes()),
                ENCUT_eV=incar['ENCUT'],ionic_or_displacement_calculations=len(iterations),max_SCF_iterations=max(iterations),gamma_imaginary_frequencies_THz=imaginary))
        comparison=assess_tensor(*tensors,.05,denominator='result')
        if not comparison['accepted'] or not np.allclose(tensors[1],result['Cij_GPa'],atol=1e-8,rtol=0):raise ValueError('Raw tensor/report validation failed')
    symmetric=[(c+c.T)/2 for c in tensors];properties=vrh(symmetric[1])
    if any(abs(value-result['properties'][name])>1e-7 for name,value in properties.items()):raise ValueError('Derived property/report differs')
    count=1024;z=1-2*(np.arange(count)+.5)/count;phi=np.arange(count)*np.pi*(3-np.sqrt(5));sphere=np.column_stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z])
    values=np.array([[directional_young(c,n) for n in sphere] for c in symmetric]);relative=np.abs(values[1]-values[0])/values[1]
    vectors={f'DFT_cell_{axis}':parent.lattice.matrix[i] for i,axis in enumerate('abc')};directions={}
    for name,n in vectors.items():
        n=n/np.linalg.norm(n);coarse,fine=[directional_young(c,n) for c in symmetric]
        directions[name]=dict(unit_Cartesian_direction=n.tolist(),E_halfstep_GPa=fine,E_original_step_GPa=coarse)
    report=dict(phase=args.phase,source_archive=source,original_parent_archive=original,actual_scheduler_accounting=scheduler,hostname=host,
        raw_native_tensor_audit_passed=True,strict_parent_geometry_passed=True,parent_force_eV_A=force,parent_stress_component_GPa=stress,
        parent_CONTCAR_sha256=sha(parent_payload),parent_composition=dict(Counter(site.specie.symbol for site in parent)),parent_NELECT=neutral['NELECT'],
        final_relaxation_stage=final_stage,properties=properties,Cij_GPa=tensors[1].tolist(),tensor_comparison=comparison,raw_evidence=evidence,
        native_host_calibration=dict(path=str(calibration_path.relative_to(ROOT)),sha256=sha(calibration_path.read_bytes())),directions=directions,
        sampled_directional_E_range_GPa=[float(values[1].min()),float(values[1].max())],sampled_maximum_directional_step_change=float(relative.max()),
        global_directional_extrema_proven=False,gamma_soft_mode_flag=any(f>.6 for row in evidence for f in row['gamma_imaginary_frequencies_THz']),
        full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,production_MD_admitted=False,
        scope='Stricter-parent numerical PBE elasticity only; original tensor/transport records retained separately. Positive Cij is not full internal stability or fracture toughness.')
    out=ROOT/args.output if args.output else ROOT/'results/strict_bulk_GPU_native_raw_audits'/f'{args.phase}_job_{args.job}';out.mkdir(parents=True,exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(report,indent=2));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),properties=properties,force=force,stress=stress,tensor_comparison=comparison,gamma_soft_mode_flag=report['gamma_soft_mode_flag'],directional_E_range=report['sampled_directional_E_range_GPa'])))

if __name__=='__main__':main()
