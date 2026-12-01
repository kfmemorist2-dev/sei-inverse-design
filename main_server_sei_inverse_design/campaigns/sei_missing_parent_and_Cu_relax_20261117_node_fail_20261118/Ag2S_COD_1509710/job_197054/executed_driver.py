"""Frozen three-material scalar-PBE cohort: actual GPU convergence and parent QA."""
from pathlib import Path
import hashlib,json,os,re,shutil,sys,tarfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from crystal_level1_contract import gamma_mesh,static_difference,require_GPU_environment
from run_bulk_pilot import run
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from ase.io import read

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,value):
    temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_text(json.dumps(value,indent=2,allow_nan=False));temporary.replace(path)


def main():
    require_GPU_environment(os.environ)
    package=Path(__file__).resolve().parent;manifest=json.loads((package/'manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen cohort package changed')
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_text())
    if approval.get('accepted') is not True or approval.get('binary_sha256')!=manifest['required_GPU_binary_sha256']:
        raise ValueError('Cohort requires its frozen approved GPU binary')
    entry=manifest['materials'][int(os.environ['SLURM_ARRAY_TASK_ID'])]
    if entry.get('repair_TCP'):os.environ['SEI_MPI_TCP_DIAGNOSTIC']='1'
    rootwork=ROOT/'campaigns/sei_missing_parent_and_Cu_relax_20261117_node_fail_20261118'/entry['case']
    # A fresh version is required to recover any earlier case; never overwrite science.
    rootwork.mkdir(parents=True,exist_ok=False)
    work=rootwork/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir()
    state=dict(stage='PAW_and_GPU_preflight',source=entry,package_manifest_sha256=sha(package/'manifest.json'),
               Slurm_job=os.environ['SLURM_JOB_ID'],CPU_scientific_fallback=False,DFT_property_admitted=False)
    save(work/'status.json',state);shutil.copy2(Path(__file__),work/'executed_driver.py')
    save(work/'frozen_manifest.json',manifest)
    try:
        expected=entry['PAW_metadata'];potcar=work/'POTCAR'
        with tarfile.open(manifest['PAW_archive'],'r:gz') as archive,potcar.open('wb') as output:
            for paw in expected:
                member=archive.extractfile(paw['species']+'/POTCAR')
                if member is None:raise ValueError('Missing selected PAW')
                data=member.read()
                if hashlib.sha256(data).hexdigest()!=paw['sha256']:raise ValueError('Selected PAW bytes changed')
                output.write(data)
        save(work/'paw_metadata.json',expected)
        if min(manifest['cutoffs_eV'])<1.3*max(p['ENMAX_eV'] for p in expected):raise ValueError('Initial cutoff below frozen minimum')
        source=package/entry['POSCAR'];structure=read(source,format='vasp')
        counts={element:structure.get_chemical_symbols().count(element) for element in entry['species_order']}
        signature=[dict(atomspertype=counts[element],element=element,valence=paw['ZVAL'],pseudopotential=paw['TITEL']) for element,paw in zip(entry['species_order'],expected)]
        points=[]

        def point(label,position,cut,mesh,relax=False):
            require_GPU_environment(os.environ)
            folder=work/label;folder.mkdir()
            fields=dict(SYSTEM=entry['case']+'_'+label,ENCUT=cut,EDIFF=1e-9,PREC='Accurate',LREAL='.FALSE.',
                        ADDGRID='.TRUE.',LASPH='.TRUE.',GGA='PE',ISPIN=1,ISMEAR=0,SIGMA=.05,ISYM=2,
                        NELECT=entry['NELECT'],NELM=160,ALGO=entry.get('repair_ALGO','Normal'),IBRION=2 if relax else -1,
                        NSW=2 if relax else 0,ISIF=3 if relax else 2,POTIM=.1,EDIFFG=0 if relax else -.003,
                        LWAVE='.FALSE.',LCHARG='.FALSE.',NCORE=1,NPAR=1,KPAR=1)
            if 'spin_probe_label' in entry:
                moments=entry['spin_moments']
                fields.update(ISPIN=1 if moments is None else 2,ISYM=0)
                if moments is not None:fields['MAGMOM']=' '.join(map(str,moments))
            if fields['ALGO']=='All':fields.update(TIME=.05)
            (folder/'INCAR').write_text(''.join(k+' = '+str(v)+'\n' for k,v in fields.items()))
            (folder/'KPOINTS').write_text('Frozen cohort unshifted Gamma mesh\n0\nGamma\n'+' '.join(map(str,mesh))+'\n0 0 0\n')
            state.update(stage='actual_GPU_'+label,cutoff_eV=cut,kmesh=mesh);save(work/'status.json',state)
            result=run(folder,position,potcar)
            require_normal_gpu_termination((folder/'OUTCAR').read_bytes(),(folder/'vasp.stdout').read_bytes())
            require_same_paw((folder/'vasprun.xml').read_bytes(),signature)
            quantum=charge_and_result(folder)
            if 'spin_probe_label' in entry:
                import xml.etree.ElementTree as ET
                actual_parameters=ET.parse(folder/'vasprun.xml').getroot().find('parameters')
                if int(actual_parameters.find(".//i[@name='ISPIN']").text)!=fields['ISPIN']:
                    raise ValueError('Executed spin channel differs from frozen branch')
            if quantum['charge_e']!=0 or quantum['NELECT']!=entry['NELECT'] or len(quantum['forces_eV_A'])!=entry['atoms']:
                raise ValueError('Actual neutral composition/electron count differs')
            if not all(np.isfinite(value).all() for value in [np.array(result['energy_eV']),np.array(result['stress_GPa']),quantum['forces_eV_A']]):
                raise ValueError('Nonfinite raw energy/derivative')
            result.update(label=label,ENCUT_eV=cut,kmesh=mesh,XML_sha256=sha(folder/'vasprun.xml'),CONTCAR_sha256=sha(folder/'CONTCAR'))
            points.append(result);save(work/'partial_result.json',dict(points=points))
            return result,folder/'CONTCAR'

        mesh=gamma_mesh(structure.cell.array,.20);previous=None;cutoff_control=None
        for cut in manifest['cutoffs_eV']:
            result,_=point('cut'+str(cut),source,cut,mesh)
            if previous is not None:
                cutoff_control=static_difference(previous,result,entry['atoms'])
                if cutoff_control['accepted']:break
            previous=result
        if not cutoff_control or not cutoff_control['accepted']:
            state.update(stage='requires_more_cutoff_convergence',cutoff_control=cutoff_control);save(work/'status.json',state);return
        reference=result;kpoint_control=None
        for spacing in [.16,.128,.1024]:
            refined=gamma_mesh(structure.cell.array,spacing)
            if refined==mesh:continue
            candidate,_=point('kspacing_'+str(spacing),source,cut,refined)
            kpoint_control=static_difference(reference,candidate,entry['atoms']);mesh=refined;reference=candidate
            if kpoint_control['accepted']:break
        if not kpoint_control or not kpoint_control['accepted']:
            state.update(stage='requires_more_kpoint_convergence',kpoint_control=kpoint_control);save(work/'status.json',state);return
        position=package/entry['restart_POSCAR'] if entry.get('restart_POSCAR') else source
        consecutive=0
        for index in range(1,161):
            result,position=point(f'relax_chunk_{index:03d}',position,cut,mesh,relax=True)
            passed=result['max_force_eV_A']<=.005 and float(abs(np.array(result['stress_GPa'])).max())<=.05
            consecutive=consecutive+1 if passed else 0
            if consecutive>=2:break
        else:
            state.update(stage='parent_requires_further_relaxation',parent=result,consecutive_parent_gates=consecutive);save(work/'status.json',state);return
        parent_passed=result['max_force_eV_A']<=.005 and float(abs(np.array(result['stress_GPa'])).max())<=.05
        if not parent_passed:
            state.update(stage='parent_requires_further_relaxation',parent=result);save(work/'status.json',state);return
        final_atoms=read(position,format='vasp');mesh=[max(a,b) for a,b in zip(mesh,gamma_mesh(final_atoms.cell.array,.16))]
        final,_=point('final_static',position,cut,mesh)
        cutoff_check,_=point('final_cutoff_control',position,cut+100,mesh)
        fine=[max(a+1,b) for a,b in zip(mesh,gamma_mesh(final_atoms.cell.array,.128))]
        kpoint_check,_=point('final_kpoint_control',position,cut,fine)
        final_controls=dict(cutoff=static_difference(final,cutoff_check,entry['atoms']),kpoint=static_difference(final,kpoint_check,entry['atoms']))
        final_parent_passed=final['max_force_eV_A']<=.005 and float(abs(np.array(final['stress_GPa'])).max())<=.05
        passed=final_parent_passed and all(c['accepted'] for c in final_controls.values())
        save(work/'result.json',dict(source=entry,points=points,parent_QA_passed=final_parent_passed,
            initial_cutoff_control=cutoff_control,initial_kpoint_control=kpoint_control,final_controls=final_controls,
            provisional_parent_and_controls_passed=passed,requires_independent_raw_audit=True,
            electronic_gap_analysis_pending=True,formation_energy_eV_atom=None,energy_above_hull_eV_atom=None,
            elastic_tensor=None,ionic_conductivity_S_cm=None,full_phonon_stability_verified=False,
            stable_phase_claimed=False,DFT_property_admitted=False))
        state.update(stage='closed_parent_requires_independent_raw_audit' if passed else 'closed_parent_requires_numerical_review')
        save(work/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise


if __name__=='__main__':main()
