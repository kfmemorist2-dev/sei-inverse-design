"""P40 independent-backend replica of frozen alpha_Li3N_buckling_variable_cell_GPU_v1.

Provenance: source package tarball sha256=4da8022e9f4fc545b37135dc3fffd8feacef75013c6ce3e80fc39c24dd992f54
(= deployment/alpha_Li3N_buckling_variable_cell_GPU_v1 on <MAIN_HPC_HOST>, manifest-frozen 2026-11-11).
Protocol constants (INCAR fields, meshes, chunked-relax loop, controls) copied VERBATIM from the frozen
run_crystal_cohort_level1_GPU_v1.py; QA helpers imported from the staged frozen contract files.

Backend: P40 parity-approved binary (runtime/periodic_DFT_approved.json accepted=true, binary_sha256
43aff596...) which DIFFERS from the package's frozen main-GPU binding (required_GPU_binary_sha256
78785c96...). The frozen package itself is NOT executed (its digest + backend bindings are untouched);
main-server Slurm job 195977 remains the sanctioned path for the frozen backend. This run is a
clearly-labeled independent-backend replica: result.json carries DFT_property_admitted=false and
requires_independent_raw_audit=true.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,shutil,socket,subprocess,sys,time
import xml.etree.ElementTree as ET
import numpy as np

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--project',type=Path,default=Path('<P40_SERVER_ROOT>/sei_inverse_design'))
    p.add_argument('--job',required=True);p.add_argument('--case',choices=['buckled','center'],required=True)
    p.add_argument('--gpu',type=int,required=True)
    args=p.parse_args();root=args.project
    out=root/'queue'/args.job;out.mkdir(exist_ok=False)
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),stage='starting',case=args.case,
        physical_gpu=args.gpu,created_utc=datetime.now(timezone.utc).isoformat(),
        CPU_scientific_fallback=False,DFT_property_admitted=False,
        replica_kind='independent_backend_replica_P40')
    def save(path,obj):
        temporary=Path(str(path)+'.tmp');temporary.write_text(json.dumps(obj,indent=2,allow_nan=False));temporary.replace(path)
    def update(**fields):
        state.update(fields);save(out/'status.json',state)
    update()
    try:
        package=root/'deployment/alpha_Li3N_buckling_variable_cell_P40replica_v1'
        manifest=json.loads((package/'manifest.json').read_text())
        update(stage='backend_approval_check')
        approved=json.loads((root/'runtime/periodic_DFT_approved.json').read_text())
        if approved.get('accepted') is not True:raise ValueError('P40 runtime backend not accepted')
        binary=Path(approved['binary'])
        if sha(binary)!=approved['binary_sha256']:raise ValueError('P40 approved binary changed')
        launcher=list(approved['MPI_launcher']);mpi_bin=str(Path(launcher[0]).parent)
        update(backend_binary_sha256=approved['binary_sha256'],frozen_required_binary_sha256=manifest['required_GPU_binary_sha256'])
        # GPU idle guard (parity-driver pattern)
        smi='nvidia-smi'
        observation=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
        (out/'GPU_before.csv').write_text(observation);smi_fields=[s.strip() for s in observation.split(',')]
        if int(smi_fields[3])>256 or int(smi_fields[4])>78:raise RuntimeError('GPU busy or temperature above launch threshold')
        # POTCAR from P40 species library, sha-verified against frozen manifest
        update(stage='PAW_preflight')
        entry=next(m for m in manifest['materials'] if m['case']==args.case)
        expected=entry['PAW_metadata'];potcar=out/'POTCAR'
        with potcar.open('wb') as output:
            for paw in expected:
                member=root/'runtime/private_PAW_supplement_v1/potpaw_PBE'/paw['species']/'POTCAR'
                data=member.read_bytes()
                if hashlib.sha256(data).hexdigest()!=paw['sha256']:raise ValueError('Selected PAW bytes differ: '+paw['species'])
                output.write(data)
        if sha(potcar)!=manifest['expected_combined_PAW_sha256']:raise ValueError('Combined PAW differs from frozen expectation')
        # frozen contract helpers (imported verbatim from staged frozen files)
        sys.path.insert(0,str(package))
        from crystal_level1_contract import gamma_mesh,static_difference
        from queue_dedicated_DFT_parity import charge_and_result
        from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
        from vasp_runtime_precision_contract import require_actual_ediff
        from ase.io import read as ase_read
        # work dir (never overwrite)
        work=root/'campaigns/alpha_Li3N_buckling_variable_cell_P40replica_v1'/args.case/args.job
        work.mkdir(parents=True,exist_ok=False)
        save(work/'frozen_manifest.json',manifest)
        (work/'backend_approval.json').write_text(json.dumps(approved,indent=2))
        shutil.copy2(__file__,work/'executed_driver.py')
        structure=ase_read(package/entry['POSCAR'],format='vasp')
        counts={element:structure.get_chemical_symbols().count(element) for element in entry['species_order']}
        signature=[dict(atomspertype=counts[element],element=element,valence=paw['ZVAL'],pseudopotential=paw['TITEL'])
                   for element,paw in zip(entry['species_order'],expected)]
        env=os.environ.copy()
        for key,value in approved['runtime_environment'].items():env[key]=value
        env['CUDA_VISIBLE_DEVICES']=smi_fields[1];env['CUDA_DEVICE_ORDER']='PCI_BUS_ID'
        env['PATH']=mpi_bin+':'+env['PATH']
        points=[]
        def point(label,position,cut,mesh,relax=False):
            folder=work/label;folder.mkdir()
            vfields=dict(SYSTEM=entry['case']+'_'+label,ENCUT=cut,EDIFF=1e-9,PREC='Accurate',LREAL='.FALSE.',
                        ADDGRID='.TRUE.',LASPH='.TRUE.',GGA='PE',ISPIN=1,ISMEAR=0,SIGMA=.05,ISYM=0,
                        NELECT=entry['NELECT'],NELM=160,ALGO='Normal',IBRION=2 if relax else -1,
                        NSW=8 if relax else 0,ISIF=3 if relax else 2,POTIM=.15,EDIFFG=-.0001,PSTRESS=0,
                        LWAVE='.FALSE.',LCHARG='.FALSE.',NCORE=1,NPAR=1,KPAR=1)
            (folder/'INCAR').write_text(''.join(k+' = '+str(v)+'\n' for k,v in vfields.items()))
            (folder/'KPOINTS').write_text('Frozen cohort unshifted Gamma mesh\n0\nGamma\n'+' '.join(map(str,mesh))+'\n0 0 0\n')
            shutil.copy2(position,folder/'POSCAR');shutil.copy2(potcar,folder/'POTCAR')
            update(stage='actual_GPU_'+label,cutoff_eV=cut,kmesh=mesh)
            samples=[]
            with (folder/'vasp.stdout').open('w') as stream:
                process=subprocess.Popen(launcher+[str(binary)],cwd=folder,env=env,stdout=stream,stderr=subprocess.STDOUT)
                while process.poll() is None:
                    value=subprocess.run([smi,'--id='+str(args.gpu),'--query-gpu=index,memory.used,utilization.gpu',
                        '--format=csv,noheader,nounits'],capture_output=True,text=True)
                    samples.append(value.stdout);time.sleep(5)
            (work/(label+'_GPU_use.json')).write_text(json.dumps(samples))
            if process.returncode:raise RuntimeError('GPU DFT exited '+str(process.returncode)+' in '+label)
            require_normal_gpu_termination((folder/'OUTCAR').read_bytes(),(folder/'vasp.stdout').read_bytes())
            require_same_paw((folder/'vasprun.xml').read_bytes(),signature)
            tree=ET.parse(folder/'vasprun.xml')
            require_actual_ediff((folder/'OUTCAR').read_bytes(),1e-9,tree.find("parameters//i[@name='EDIFF']").text.strip())
            if not 1<=len(tree.findall('calculation'))<=(8 if relax else 1):raise ValueError('Ionic cap exceeded')
            quantum=charge_and_result(folder)
            if quantum['charge_e']!=0 or quantum['NELECT']!=entry['NELECT'] or len(quantum['forces_eV_A'])!=entry['atoms']:
                raise ValueError('Actual neutral composition/electron count differs')
            stress_GPa=np.array(quantum['stress_VASP_kbar'],float)*.1
            if not all(np.isfinite(value).all() for value in
                       [np.array(quantum['energy_eV'],float),stress_GPa,np.array(quantum['forces_eV_A'],float)]):
                raise ValueError('Nonfinite raw energy/derivative')
            result=dict(label=label,ENCUT_eV=cut,kmesh=list(mesh),
                energy_eV=float(quantum['energy_eV']),
                forces_eV_A=np.array(quantum['forces_eV_A'],float).tolist(),
                stress_GPa=stress_GPa.tolist(),
                max_force_eV_A=float(np.max(np.abs(np.array(quantum['forces_eV_A'],float)))),
                stress_GPa_max=float(np.abs(stress_GPa).max()),
                charge_e=float(quantum['charge_e']),NELECT=float(quantum['NELECT']),
                XML_sha256=sha(folder/'vasprun.xml'),CONTCAR_sha256=sha(folder/'CONTCAR'))
            points.append(result);save(work/'partial_result.json',dict(points=points))
            return result,folder/'CONTCAR'
        cut=1150;mesh=[17,17,15];position=package/entry['POSCAR'];consecutive=0
        for index in range(1,41):
            result,position=point(f'relax_chunk_{index:02d}',position,cut,mesh,relax=True)
            good=result['max_force_eV_A']<=.0001 and result['stress_GPa_max']<=.05
            consecutive=consecutive+1 if good else 0
            if consecutive>=2:break
        else:
            update(stage='parent_requires_further_relaxation');save(work/'parent_state.json',dict(points=points));return
        final_atoms=ase_read(position,format='vasp')
        mesh=[max(a,b) for a,b in zip(mesh,gamma_mesh(final_atoms.cell.array,.16))]
        final,_=point('final_static',position,cut,mesh)
        cutoff_check,_=point('final_cutoff_control',position,cut+100,mesh)
        fine=[max(a+1,b) for a,b in zip(mesh,[21,21,19])]
        kpoint_check,_=point('final_kpoint_control',position,cut,fine)
        final_controls=dict(cutoff=static_difference(final,cutoff_check,entry['atoms']),
                            kpoint=static_difference(final,kpoint_check,entry['atoms']))
        final_parent_passed=final['max_force_eV_A']<=.0001 and final['stress_GPa_max']<=.05
        passed=final_parent_passed and all(c['accepted'] for c in final_controls.values())
        save(work/'result.json',dict(source=entry,points=points,parent_QA_passed=final_parent_passed,
            initial_cutoff_control=None,initial_kpoint_control=None,final_controls=final_controls,
            provisional_parent_and_controls_passed=passed,requires_independent_raw_audit=True,
            electronic_gap_analysis_pending=True,formation_energy_eV_atom=None,energy_above_hull_eV_atom=None,
            elastic_tensor=None,ionic_conductivity_S_cm=None,full_phonon_stability_verified=False,
            stable_phase_claimed=False,DFT_property_admitted=False,
            replica=dict(kind='independent_backend_replica_P40',
                source_package='alpha_Li3N_buckling_variable_cell_GPU_v1',
                source_pkg_tgz_sha256='4da8022e9f4fc545b37135dc3fffd8feacef75013c6ce3e80fc39c24dd992f54',
                frozen_required_binary_sha256=manifest['required_GPU_binary_sha256'],
                backend_binary_sha256=approved['binary_sha256'],backend_binary=approved['binary'],
                host=socket.gethostname(),physical_gpu=args.gpu,
                note='Frozen package NOT executed (sha-bound to main GPU backend); Slurm 195977 remains sanctioned path; independent raw audit required before any admission.')))
        update(stage='closed_parent_requires_independent_raw_audit' if passed else 'closed_parent_requires_numerical_review',
               finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:
        update(stage='failed_requires_review',error=str(exc));raise

if __name__=='__main__':main()
