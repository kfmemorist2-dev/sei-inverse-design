"""Continue the rejected auxiliary reference at higher precision; preserve old raw."""
from pathlib import Path
import hashlib
import json
import math
import os
import sys
import tarfile
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import run,save
from queue_dedicated_DFT_parity import charge_and_result
from periodic_DFT_contract import compare_static,assess_relaxed


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_incar(source,path,changes):
    kept=[line for line in source.splitlines() if line.split('=',1)[0].strip().upper() not in changes]
    path.write_text('\n'.join(kept)+'\n'+''.join(k+' = '+str(v)+'\n' for k,v in changes.items()))


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):raise RuntimeError('Actual approved Slurm GPU required')
    parent=ROOT/'campaigns/contact_reference_DFT_v1/Li3P';old=json.loads((parent/'result.json').read_text());old_state=json.loads((parent/'status.json').read_text())
    if old['energy_reference_accepted'] or old_state['stage']!='final_geometry_or_convergence_requires_review':raise ValueError('Require an explicit closed rejected reference')
    paw_meta=json.loads((parent/'paw_metadata.json').read_text());paw=parent/'POTCAR'
    with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as z:pieces=[z.extractfile(r['species']+'/POTCAR').read() for r in paw_meta]
    if [hashlib.sha256(b).hexdigest() for b in pieces]!=[r['sha256'] for r in paw_meta] or b''.join(pieces)!=paw.read_bytes():raise ValueError('Original private PAW bytes changed')
    work=ROOT/'campaigns/auxiliary_energy_continuation_v1/Li3P'/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir(parents=True,exist_ok=False)
    (work/'executed_driver.py').write_bytes(Path(__file__).read_bytes())
    state=dict(stage='preflight',Slurm_job=os.environ['SLURM_JOB_ID'],source_rejected_report_sha256=sha(parent/'result.json'),
        original_closed_parent=str(parent/'strict_relax/CONTCAR'),original_closed_parent_sha256=sha(parent/'strict_relax/CONTCAR'),CPU_fallback_allowed=False)
    save(work/'status.json',state)
    template=(parent/'strict_relax/INCAR').read_text();ref=next(r for r in old['results'] if r['name']=='final_reference')
    cutoff=int(ref['ENCUT_eV'])+200;mesh=ref['kmesh'];position=parent/'strict_relax/CONTCAR';ediffg=-.001;iteration=0
    thresholds=dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01,relaxed_fmax_eV_A=.005,relaxed_stress_component_GPa=.05)
    try:
        while True:
            folder=work/f'iteration_{iteration:03d}';folder.mkdir();relax=folder/'relax';relax.mkdir()
            (relax/'KPOINTS').write_text('Continued auxiliary mesh\n0\nGamma\n'+' '.join(map(str,mesh))+'\n0 0 0\n')
            write_incar(template,relax/'INCAR',dict(ENCUT=cutoff,IBRION=2,ISIF=3,NSW=200,POTIM=.2,EDIFF=1e-8,EDIFFG=ediffg,NELECT=28,NCORE=1,NPAR=1,KPAR=1))
            state.update(stage='actual_GPU_higher_cutoff_cell_relaxation',iteration=iteration,ENCUT_eV=cutoff,kmesh=mesh,EDIFFG_eV_A=ediffg);save(work/'status.json',state)
            run(relax,position,paw);raw=charge_and_result(relax)
            if raw['charge_e']!=0 or raw['NELECT']!=28 or len(raw['forces_eV_A'])!=8 or not np.isfinite(raw['energy_eV']):raise ValueError('Actual auxiliary composition/energy differs')
            relaxed=dict(forces_eV_A=raw['forces_eV_A'],stress_VASP_compressive_GPa=raw['stress_VASP_kbar']*.1)
            geometry=assess_relaxed(relaxed,thresholds);position=relax/'CONTCAR'
            save(folder/'geometry_check.json',geometry)
            if not geometry['accepted']:
                if ediffg>=-1e-5:raise ValueError('Tighter geometry reached SCF-scale force tolerance without meeting the unchanged stress gate')
                ediffg/=3;iteration+=1;continue
            fine=[math.ceil(v*1.3) for v in mesh];rows=[]
            for name,cut,kpoints in [('reference',cutoff,mesh),('cutoff',cutoff+200,mesh),('kfine',cutoff,fine)]:
                leaf=folder/name;leaf.mkdir()
                write_incar(template,leaf/'INCAR',dict(ENCUT=cut,IBRION=-1,ISIF=2,NSW=0,EDIFF=1e-8,NELECT=28,NCORE=1,NPAR=1,KPAR=1))
                (leaf/'KPOINTS').write_text('Final geometry auxiliary mesh\n0\nGamma\n'+' '.join(map(str,kpoints))+'\n0 0 0\n')
                state.update(stage='actual_GPU_final_'+name,iteration=iteration);save(work/'status.json',state)
                run(leaf,position,paw);q=charge_and_result(leaf)
                if q['charge_e']!=0 or q['NELECT']!=28 or not np.isfinite(q['energy_eV']):raise ValueError('Actual static charge/energy differs')
                rows.append(dict(name=name,relative_directory=str(leaf.relative_to(work)),energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist(),
                    stress_VASP_compressive_GPa=(q['stress_VASP_kbar']*.1).tolist(),ENCUT_eV=cut,kmesh=kpoints,XML_sha256=sha(leaf/'vasprun.xml')))
                save(folder/'partial_checks.json',dict(results=rows))
            comparisons=[dict(candidate=r['name'],**compare_static(rows[0],r,thresholds)) for r in rows[1:]]
            final_geometry=assess_relaxed(rows[0],thresholds)
            save(folder/'checks.json',dict(comparisons=comparisons,geometry=final_geometry))
            accepted=final_geometry['accepted'] and all(r['accepted'] for r in comparisons)
            if accepted:
                result=dict(phase='Li3P',chemical_formula='Li3P',role='auxiliary_Li_contact_product_reference',energy_reference_accepted=True,
                    energy_per_formula_eV=rows[0]['energy_eV']/2,formula_units_in_cell=2,final_geometry_checks=final_geometry,
                    final_cut_k_checks=comparisons,results=rows,iteration=iteration,method='PBE_PAW54_scalar_relativistic_no_SOC',
                    charge_e=0,NELECT=28,PAW_metadata=paw_meta,PAW_sha256=sha(paw),source_CIF_sha256=old['source_CIF_sha256'],
                    original_rejected_report_sha256=state['source_rejected_report_sha256'],old_raw_replaced=False,
                    full_phonon_stability_verified=False,ionic_conductivity_S_cm=None)
                save(work/'result.json',result);state['stage']='auxiliary_energy_reference_complete';save(work/'status.json',state);return
            if not comparisons[0]['accepted']:cutoff+=200
            if not comparisons[1]['accepted']:mesh=fine
            if not final_geometry['accepted'] and all(r['accepted'] for r in comparisons):ediffg/=3
            iteration+=1
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise


if __name__=='__main__':main()
