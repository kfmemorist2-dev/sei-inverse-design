"""Recover sampled eigenvalue observations from the actual audited parent SCF.

This performs no new DFT and does not establish an insulating phase or a
converged Brillouin-zone gap. Separate records preserve the relaxation INCAR.
"""
import json
import tempfile
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar

from crystal_property_ingest import encode, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature
from queue_dedicated_DFT_parity import charge_and_result
from run_AgF_hybrid_check import band_edges


def checked_sampled_edges(root, *, hse06=False):
    from decimal import Decimal
    def parameter(name):
        node=root.find("parameters//i[@name='"+name+"']")
        if node is None:raise ValueError('Missing actual electronic parameter '+name)
        return node.text.strip()
    if int(parameter('ISPIN'))!=1:raise ValueError('Requires actual ISPIN=1')
    for name in ['LSORBIT','LNONCOLLINEAR']:
        if parameter(name).upper() not in ['F','.FALSE.','FALSE']:
            raise ValueError('Scalar nonspin observation requires '+name+' false')
    if hse06:
        if (parameter('LHFCALC').upper() not in ['T','.TRUE.','TRUE']
            or float(parameter('AEXX'))!=.25 or float(parameter('HFSCREEN'))!=.2):
            raise ValueError('Actual HSE06 functional parameters differ')
    elif parameter('LHFCALC').upper() not in ['F','.FALSE.','FALSE']:
        raise ValueError('PBE observation requires LHFCALC false')
    if parameter('GGA').upper()!='PE':raise ValueError('Requires actual PBE GGA=PE')
    nelect=float(parameter('NELECT'))
    if not np.isfinite(nelect) or nelect<2:raise ValueError('Invalid closed-shell electron count')
    eigenvalues=root.findall('calculation')[-1].findall('eigenvalues/array/set/set/set/r')
    if not eigenvalues or not all(np.isfinite(float(node.text.split()[0])) for node in eigenvalues):
        raise ValueError('Nonfinite or missing eigenvalue array')
    result=band_edges(root)
    if not all(np.isfinite(result[k]) for k in ['VBM_eV','CBM_eV','integer_filling_indirect_gap_eV']):
        raise ValueError('Nonfinite sampled band energies')
    weights=root.findall("kpoints/varray[@name='weights']/v")
    values=np.array([float(node.text) for node in weights])
    if len(values)!=result['sampled_kpoints'] or not np.isfinite(values).all() or (values<0).any():
        raise ValueError('Actual eigenvalue/irreducible-k weight mismatch')
    # VASP serializes individual weights to finite decimal precision. The sum
    # can exceed a fixed 1e-6 tolerance for dense meshes even when every printed
    # weight is a correctly rounded irreducible multiplicity. Check the actual
    # serialization interval; never renormalize or silently replace weights.
    decimals=[Decimal(node.text.strip()) for node in weights]
    rounding_bound=sum((Decimal(1).scaleb(v.as_tuple().exponent)/2 for v in decimals),Decimal(0))
    if abs(sum(decimals,Decimal(0))-Decimal(1))>rounding_bound+Decimal('1e-14'):
        raise ValueError('Actual irreducible-k weights do not normalize within printed precision')
    return result


def ingest_parent_electronic(connection,root):
    imported=[];skipped=[]
    parents=connection.execute("SELECT c.id,c.single_phase_id,c.model_scope_json,c.provenance_json,g.raw_structure_sha256,g.structure_json FROM calculation_record c JOIN calculation_geometry g ON g.calculation_id=c.id WHERE c.calculation_type='native_elastic_halfstep' ORDER BY c.id").fetchall()
    audits=[]
    for parent_id,phase_id,scope_json,provenance_json,parent_sha,structure_json in parents:
        scope=json.loads(scope_json);provenance=json.loads(provenance_json)
        # Odd-electron metallic reference has no nonspin integer closed shell.
        if scope['phase'] in ('Li','Ag'):
            skipped.append(dict(phase=scope['phase'],reason='Odd-electron reference; integer closed-shell gap estimator inapplicable'))
            continue
        archive=provenance['source_archive'];path=root/'results/server_bundles'/archive['file']
        if sha(path.read_bytes())!=archive['sha256']:raise ValueError('Electronic parent archive changed')
        member=provenance['parent_member'];prefix=member.rsplit('/',1)[0]+'/'
        with zipfile.ZipFile(path) as source,tempfile.TemporaryDirectory() as tmp:
            payload=source.read(member)
            if sha(payload)!=parent_sha:raise ValueError('Electronic actual parent differs from elastic parent')
            structure=Structure.from_dict(json.loads(structure_json));folder=Path(tmp)
            for name in ['INCAR','vasprun.xml']:(folder/name).write_bytes(source.read(prefix+name))
            xml=(folder/'vasprun.xml').read_bytes();xmlroot=ET.fromstring(xml)
            q=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml')
            if atoms.get_chemical_symbols()!=[site.specie.symbol for site in structure] or not np.allclose(atoms.cell.array,structure.lattice.matrix,atol=1e-7,rtol=0):raise ValueError('Electronic parent species/cell mismatch')
            _,distance=find_mic(atoms.positions-structure.cart_coords,atoms.cell,pbc=True)
            if max(distance)>1e-5 or q['charge_e']!=0 or q['NELECT']!=scope['NELECT']:raise ValueError('Electronic parent geometry/state mismatch')
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']).max()*.1)
            if not np.isfinite(force+stress) or force>.005 or stress>.05:raise ValueError('Electronic parent geometry gate fails')
            edges=checked_sampled_edges(xmlroot)
            incar_bytes=source.read(prefix+'INCAR');kpoint_bytes=source.read(prefix+'KPOINTS')
            incar=dict(Incar.from_file(folder/'INCAR'));mesh=unshifted_gamma_mesh(kpoint_bytes.decode())
            actual_cut=float(xmlroot.find("incar/i[@name='ENCUT']").text)
            if abs(actual_cut-incar['ENCUT'])>1e-7:raise ValueError('Electronic actual/input cutoff differs')
            actual_mesh=[int(x) for x in xmlroot.find("kpoints/generation/v[@name='divisions']").text.split()]
            if actual_mesh!=list(mesh):raise ValueError('Electronic actual/input mesh differs')
            method=dict(INCAR=incar,actual_ENCUT_eV=actual_cut,kmesh=mesh,actual_XML_PAW_signature=paw_signature(xml),
                        method='scalar nonspin PBE; final relaxation SCF eigenvalues',new_DFT_performed=False,
                        energy_reference='Internal VASP eigenvalue zero only; not vacuum alignment or electrochemical potential')
        audit=dict(phase=scope['phase'],elastic_parent_calculation_id=parent_id,actual_parent_raw_sha256=parent_sha,
                   source_archive=archive,parent_member=member,XML_member=prefix+'vasprun.xml',XML_sha256=sha(xml),
                   INCAR_sha256=sha(incar_bytes),KPOINTS_sha256=sha(kpoint_bytes),
                   all_SCF_steps_passed=True,actual_charge_e=q['charge_e'],actual_NELECT=q['NELECT'],
                   actual_parent_force_eV_A=force,actual_parent_stress_component_GPa=stress,
                   method=method,observations=edges,
                   scope=dict(sampled_integer_filling_only=True,separate_static_calculation=False,
                              band_gap_k_cutoff_converged=False,full_BZ_gap_verified=False,
                              electronic_insulation_verified=False,electronic_conductivity_assigned=False,
                              full_phonon_stability_verified=False,multiobjective_ranking_admitted=False),
                   parser_code_sha256={name:sha((root/'scripts'/name).read_bytes()) for name in ['crystal_electronic_ingest.py','run_AgF_hybrid_check.py','queue_dedicated_DFT_parity.py']})
        audits.append((audit,phase_id,structure_json,scope))
    report=dict(kind='actual_relaxed_parent_sampled_eigenvalue_recovery',new_DFT_performed=False,audits=[row[0] for row in audits],skipped=skipped)
    output=root/'results/crystal_database_v1/parent_electronic_raw_audit.json'
    output.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    audit_sha=sha(output.read_bytes());relative=output.relative_to(root).as_posix()
    for audit,phase_id,structure_json,scope in audits:
        calc=audit['elastic_parent_calculation_id']+':parent_electronic';geometry=calc+':relaxed_parent'
        observation_scope=dict(scope,**audit['scope'])
        connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',
                           (calc,phase_id,'relaxation_last_SCF_sampled_electronic',encode(audit['method']),encode(observation_scope),relative,audit_sha,encode(audit)))
        connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',(geometry,calc,'actual_relaxed_parent',audit['actual_parent_raw_sha256'],structure_json))
        for key in ['VBM_eV','CBM_eV','integer_filling_indirect_gap_eV']:
            connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',
                               (calc+':'+key,calc,geometry,key,encode(audit['observations'][key]),'eV','sampled_eigenvalues_only_no_gap_convergence_or_insulation_admission',encode(audit['scope']),0))
        imported.append(dict(calculation_id=calc,phase=scope['phase'],observations=3,actual_parent_raw_sha256=audit['actual_parent_raw_sha256'],source_audit=relative))
    return imported
