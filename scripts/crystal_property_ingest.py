"""Materialize typed observations at their actual DFT parent, never at an idealized CIF."""
from pathlib import Path
import hashlib,json,tempfile,zipfile,sys
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from ase.io import read
from ase.geometry import find_mic
from queue_dedicated_DFT_parity import charge_and_result
from native_elastic_contract import read_native_tensor,native_workflow_from_incar_text
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature,require_same_paw


def sha(data):return hashlib.sha256(data).hexdigest()
def encode(value):return json.dumps(value,ensure_ascii=False,allow_nan=False)


def store_elastic(connection,calc,parent_phase,method,scope,audit_file,audit_sha,provenance,payload,structure,tensor,properties,controls,*,calculation_type="native_elastic_halfstep"):
    geometry=calc+':undisplaced_parent'
    connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',
                       (calc,parent_phase,calculation_type,encode(method),encode(scope),audit_file,audit_sha,encode(provenance)))
    connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',
                       (geometry,calc,'undisplaced_relaxed_parent',sha(payload),encode(structure.as_dict())))
    observations=[('Cij',tensor.tolist(),'GPa')]+[(key,value,'dimensionless' if key in ['B_over_G','poisson'] else 'GPa') for key,value in properties.items()]
    quality='numerically_verified_elastic_at_Gamma_unstable_parent' if scope.get('gamma_soft_mode_flag') else 'numerically_verified_elastic_only'
    for name,value,unit in observations:
        connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',
                           (calc+':'+name,calc,geometry,name,encode(value),unit,quality,encode(controls),0))
    return dict(calculation_id=calc,phase=scope['phase'],actual_parent_raw_sha256=sha(payload),observations=len(observations),source_audit=audit_file)


def ingest_verified_elastic(connection,root,seeds,source_to_id):
    sys.path.insert(0,str(root))
    from sei import vrh
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'))
    imported=[]
    for phase,file in sorted(registry.get('strict_bulk_GPU_native_audits',{}).items()):
        audit_path=root/file;audit=json.loads(audit_path.read_text())
        if not audit['raw_native_tensor_audit_passed'] or not audit['strict_parent_geometry_passed']:
            raise ValueError('Typed elastic import requires its strict original raw audit')
        seed=next(s for s in seeds if s['phase']==phase)
        parent_phase=source_to_id[('COD',seed['cod_id'])]
        original_path=root/'results/server_bundles'/audit['original_parent_archive']['file']
        source_path=root/'results/server_bundles'/audit['source_archive']['file']
        if sha(original_path.read_bytes())!=audit['original_parent_archive']['sha256'] or sha(source_path.read_bytes())!=audit['source_archive']['sha256']:
            raise ValueError('Typed import archive identity differs')
        if sha((root/'inputs/cod'/(seed['cod_id']+'.cif')).read_bytes())!=seed['source_sha256']:
            raise ValueError('Original experimental seed lineage differs')
        job=audit['actual_scheduler_accounting'].split('|')[1]
        prefix=f'campaigns/bulk_seed_relax_continuation_v1/{phase}/job_{job}/'
        parent_stage=audit['final_relaxation_stage']
        with zipfile.ZipFile(original_path) as original,zipfile.ZipFile(source_path) as source,tempfile.TemporaryDirectory() as tmp:
            if original.read(f'campaigns/bulk_pilot_v1/{phase}/POSCAR')!=(root/'campaigns/bulk_pilot_v1'/phase/'POSCAR').read_bytes():
                raise ValueError('Prepared seed/input archive differs')
            payload=source.read(prefix+parent_stage+'/CONTCAR')
            if sha(payload)!=audit['parent_CONTCAR_sha256']:raise ValueError('Actual DFT parent hash differs')
            structure=Structure.from_str(payload.decode(),fmt='poscar')
            if structure.composition.get_el_amt_dict()!=audit['parent_composition']:raise ValueError('Actual DFT parent composition differs')
            folder=Path(tmp)
            for name in ['INCAR','vasprun.xml']:(folder/name).write_bytes(source.read(prefix+parent_stage+'/'+name))
            quantum=charge_and_result(folder);actual=read(folder/'vasprun.xml',format='vasp-xml')
            parent_paw=paw_signature((folder/'vasprun.xml').read_bytes())
            if actual.get_chemical_symbols()!=[s.specie.symbol for s in structure] or not np.allclose(actual.cell.array,structure.lattice.matrix,atol=1e-7,rtol=0):
                raise ValueError('Parent XML species/cell differs')
            _,distances=find_mic(actual.positions-structure.cart_coords,actual.cell,pbc=True)
            if max(distances)>1e-5 or quantum['charge_e']!=0 or quantum['NELECT']!=audit['parent_NELECT']:
                raise ValueError('Parent quantum geometry/state differs')
            if np.linalg.norm(quantum['forces_eV_A'],axis=1).max()>.005 or abs(quantum['stress_VASP_kbar']).max()*.1>.05:
                raise ValueError('Parent force/stress gate fails during materialization')
            for evidence in audit['raw_evidence']:
                require_same_paw(source.read(prefix+evidence['stage']+'/vasprun.xml'),parent_paw)
                for name,key in [('vasprun.xml','XML_sha256'),('OUTCAR','OUTCAR_sha256')]:
                    if sha(source.read(prefix+evidence['stage']+'/'+name))!=evidence[key]:raise ValueError('Raw tensor derivative evidence differs')
            # Native finite-difference XML ends at displaced atoms: bind Cij to POSCAR instead.
            tensor_parent=source.read(prefix+'elastic1/POSCAR')
            if tensor_parent!=payload:raise ValueError('Tensor was evaluated at a different relaxed parent')
            outcar=source.read(prefix+'elastic1/OUTCAR');(folder/'elastic.OUTCAR').write_bytes(outcar)
            tensor=read_native_tensor(folder/'elastic.OUTCAR')
            if not np.allclose(tensor,audit['Cij_GPa'],atol=1e-8,rtol=0):raise ValueError('Raw half-step tensor differs from audited observation')
            properties=vrh((tensor+tensor.T)/2)
            if any(abs(properties[k]-audit['properties'][k])>1e-7 for k in properties):raise ValueError('VRH materialization changed derived values')
            native_text=source.read(prefix+'elastic1/INCAR').decode()
            if native_workflow_from_incar_text(native_text)!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):
                raise ValueError('Strict typed import actual Hamiltonian/workflow differs')
            method=dict(Incar.from_str(native_text))
            method=dict(INCAR=method,kmesh=unshifted_gamma_mesh(source.read(prefix+'elastic1/KPOINTS').decode()),
                        actual_XML_PAW_signature=parent_paw,
                        Cij_representation='raw native halfstep matrix; VRH evaluated on its symmetric part',
                        parent_geometry_role='relaxed undisplaced elastic1/POSCAR, NOT final displaced native-XML coordinates',
                        coordinate_frame='actual VASP Cartesian axes',Voigt_order=['xx','yy','zz','yz','xz','xy'])
            backend=json.loads(source.read(prefix+'elastic1/GPU_backend.json'))
        scope=dict(phase=phase,charge_e=0,NELECT=audit['parent_NELECT'],atoms=len(structure),
                   original_experimental_seed_phase_id=parent_phase,reference_structure_is_DFT_relaxed=True,
                   gamma_soft_mode_flag=audit.get('gamma_soft_mode_flag'),
                   parent_phase_link_scope='experimental source family only; numerical values belong to the separately stored actual DFT geometry',
                   native_halfstep_numerical_QA=True,strict_parent_geometry_passed=True,
                   full_phonon_stability_verified=False,fracture_toughness_assigned=False,absolute_conductivity_assigned=False,
                   source_audit_scope=audit['scope'])
        provenance=dict(source_archive=audit['source_archive'],original_parent_archive=audit['original_parent_archive'],
                        parent_member=prefix+parent_stage+'/CONTCAR',parent_raw_sha256=sha(payload),
                        elastic_input_member=prefix+'elastic1/POSCAR',elastic_input_raw_sha256=sha(tensor_parent),
                        raw_evidence=audit['raw_evidence'],GPU_backend=backend,
                        native_host_calibration=audit['native_host_calibration'],
                        full_raw_audit_previously_executed=True,materialization_rechecks='archive+source/parent lineage, SCF/state/geometry, undisplaced elastic input, raw tensor and VRH equality')
        provenance['numerical_parser_code_sha256']={name:sha((root/'scripts'/name).read_bytes()) for name in ['native_elastic_contract.py','queue_dedicated_DFT_parity.py','gamma_mesh_contract.py']}
        provenance['VRH_module_sha256']=sha((root/'sei.py').read_bytes())
        controls=dict(tensor_comparison=audit['tensor_comparison'],parent_force_eV_A=audit['parent_force_eV_A'],parent_stress_component_GPa=audit['parent_stress_component_GPa'],
                      full_phonon_stability_verified=False,numerical_QA_is_not_full_phase_or_multiphase_admission=True)
        imported.append(store_elastic(connection,f'DFT:{phase}:native:{job}',parent_phase,method,scope,file,sha(audit_path.read_bytes()),provenance,payload,structure,tensor,properties,controls))
    imported.extend(ingest_original_elastic(connection,root,seeds,source_to_id,{row['phase'] for row in imported}))
    return imported


def ingest_original_elastic(connection,root,seeds,source_to_id,strict_overrides):
    sys.path.insert(0,str(root))
    from sei import vrh
    audit_file='results/bulk_directional_elastic_v2/analysis.json';path=root/audit_file
    report=json.loads(path.read_text());result=[]
    for row in report['materials']:
        phase=row['phase'];parent_audit=row['original_parent_geometry']
        if phase in strict_overrides or row['stricter_geometry_continuation_required'] or not parent_audit['stricter_force_0p005_stress_0p05_gate_passed']:
            continue
        seed=next(s for s in seeds if s['phase']==phase);phase_id=source_to_id[('COD',seed['cod_id'])]
        archive=row['source_archive'];archive_path=root/'results/server_bundles'/archive['file']
        if sha(archive_path.read_bytes())!=archive['sha256'] or archive['sha256']!=parent_audit['source_archive']['sha256']:
            raise ValueError('Original tensor/parent source archive differs')
        if sha((root/'inputs/cod'/(seed['cod_id']+'.cif')).read_bytes())!=seed['source_sha256']:
            raise ValueError('Original phase source CIF differs')
        prefix=f'campaigns/bulk_pilot_v1/{phase}/'
        with zipfile.ZipFile(archive_path) as source,tempfile.TemporaryDirectory() as tmp:
            if source.read(prefix+'POSCAR')!=(root/'campaigns/bulk_pilot_v1'/phase/'POSCAR').read_bytes():raise ValueError('Original prepared input differs')
            payload=source.read(prefix+'relax/CONTCAR');structure=Structure.from_str(payload.decode(),fmt='poscar');folder=Path(tmp)
            for name in ['INCAR','vasprun.xml']:(folder/name).write_bytes(source.read(prefix+'relax/'+name))
            if sha((folder/'vasprun.xml').read_bytes())!=parent_audit['parent_XML_sha256']:raise ValueError('Original parent XML binding differs')
            q=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml')
            parent_paw=paw_signature((folder/'vasprun.xml').read_bytes())
            if atoms.get_chemical_symbols()!=[s.specie.symbol for s in structure] or not np.allclose(atoms.cell.array,structure.lattice.matrix,atol=1e-7,rtol=0):raise ValueError('Original parent XML species/cell differs')
            _,distance=find_mic(atoms.positions-structure.cart_coords,atoms.cell,pbc=True)
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']).max()*.1)
            if max(distance)>1e-5 or q['charge_e']!=0 or force>.005 or stress>.05:raise ValueError('Original parent geometry/state gate fails')
            qa=json.loads(source.read(prefix+'elastic_QA.json'));convergence=json.loads(source.read(prefix+'convergence.json'));tensors=[]
            if not qa['accepted'] or not convergence['accepted']:raise ValueError('Original numerical QA not accepted')
            for evidence,potim in zip(row['raw_evidence'],[.015,.0075]):
                stage=evidence['stage'];leaf=folder/stage;leaf.mkdir()
                for name,key in [('OUTCAR','OUTCAR_sha256'),('vasprun.xml','XML_sha256')]:
                    data=source.read(prefix+stage+'/'+name)
                    if sha(data)!=evidence[key]:raise ValueError('Original native raw signature differs')
                    (leaf/name).write_bytes(data)
                incar=Incar.from_str(source.read(prefix+stage+'/INCAR').decode())
                if native_workflow_from_incar_text(source.read(prefix+stage+'/INCAR').decode())!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):
                    raise ValueError('Original actual Hamiltonian/workflow differs')
                if (incar['IBRION'],incar['ISIF'],incar['NFREE'])!=(6,3,2) or abs(incar['POTIM']-potim)>1e-12:
                    raise ValueError('Original native displacement workflow differs')
                if source.read(prefix+stage+'/POSCAR')!=payload:raise ValueError('Original native input is not actual relaxed parent')
                native_q=charge_and_result(leaf)
                require_same_paw((leaf/'vasprun.xml').read_bytes(),parent_paw)
                if native_q['charge_e']!=0 or native_q['NELECT']!=q['NELECT'] or len(native_q['forces_eV_A'])!=len(structure):raise ValueError('Original native quantum state differs')
                tensor=read_native_tensor(leaf/'OUTCAR')
                if abs(tensor-tensor.T).max()>.1:raise ValueError('Original raw tensor asymmetry fails')
                tensors.append(tensor)
            symmetric=[(t+t.T)/2 for t in tensors];difference=float(np.linalg.norm(symmetric[0]-symmetric[1])/np.linalg.norm(symmetric[1]))
            properties=vrh(symmetric[1])
            if difference>.05 or not np.allclose(symmetric[1],row['Cij_GPa'],atol=1e-8,rtol=0) or not np.allclose(symmetric[1],qa['Cij_GPa'],atol=1e-8,rtol=0):
                raise ValueError('Original half-step tensor QA differs')
            if any(abs(value-qa['properties'][key])>1e-7 for key,value in properties.items()):raise ValueError('Original VRH values differ')
            half_prefix=prefix+'elastic_halfstep/';backend_name=half_prefix+'GPU_backend.json';mpi_name=half_prefix+'mpi_allocation.json'
            if backend_name in source.namelist():
                backend=dict(kind='recorded_GPU_backend',metadata=json.loads(source.read(backend_name)))
                if b'OpenACC runtime initialized' not in source.read(half_prefix+'vasp.stdout'):raise ValueError('Recorded GPU backend lacks runtime evidence')
            elif mpi_name in source.namelist():backend=dict(kind='historical_CPU_MPI_metadata',metadata=json.loads(source.read(mpi_name)))
            else:backend=dict(kind='historical_backend_not_independently_identified_from_preserved_metadata',GPU_execution_claimed=False)
            method=dict(INCAR=dict(Incar.from_str(source.read(half_prefix+'INCAR').decode())),
                        actual_XML_PAW_signature=parent_paw,
                        kmesh=unshifted_gamma_mesh(source.read(half_prefix+'KPOINTS').decode()),execution_backend_evidence=backend,
                        parent_geometry_role='actual relax/CONTCAR equals both native POSCAR inputs',coordinate_frame='actual VASP Cartesian axes',
                        Voigt_order=['xx','yy','zz','yz','xz','xy'],Cij_representation='symmetric part of raw native halfstep; raw matrices retained in provenance')
        scope=dict(phase=phase,role=row['role'],charge_e=0,NELECT=q['NELECT'],atoms=len(structure),
                   original_experimental_seed_phase_id=phase_id,parent_phase_link_scope='experimental source family only; actual DFT parent separately stored',
                   reference_structure_is_DFT_relaxed=True,parent_scope='original_bulk_parent_not_new_polymorph_or_strict_continuation',
                   strict_parent_geometry_passed=True,native_halfstep_numerical_QA=True,gamma_soft_mode_flag=qa.get('gamma_soft_mode_flag'),
                   full_phonon_stability_verified=False,fracture_toughness_assigned=False,absolute_conductivity_assigned=False)
        provenance=dict(source_archive=archive,parent_member=prefix+'relax/CONTCAR',parent_raw_sha256=sha(payload),parent_XML_sha256=parent_audit['parent_XML_sha256'],
                        raw_evidence=row['raw_evidence'],raw_tensor_matrices_GPa=[t.tolist() for t in tensors],raw_QA_member=prefix+'elastic_QA.json',
                        full_raw_audit_previously_executed=True,new_DFT_performed=False,historical_backend=backend,
                        numerical_parser_sha256=sha((root/'scripts/native_elastic_contract.py').read_bytes()),VRH_module_sha256=sha((root/'sei.py').read_bytes()))
        controls=dict(parent_force_eV_A=force,parent_stress_component_GPa=stress,tensor_halfstep_relative_difference=difference,
                      source_parent_geometry_audit=parent_audit,original_frozen_convergence=convergence,
                      original_cutoff_k_convergence_report_preserved_not_reexecuted_during_materialization=True,
                      full_phonon_stability_verified=False,numerical_QA_is_not_full_phase_or_multiphase_admission=True)
        calc=f'DFT:{phase}:original_native:'+sha(payload)[:16]
        result.append(store_elastic(connection,calc,phase_id,method,scope,audit_file,sha(path.read_bytes()),provenance,payload,structure,symmetric[1],properties,controls))
    return result
