"""Collect and independently audit only closed endpoint calls while controllers continue."""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import hashlib
import json
import subprocess
import tempfile
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar
from audit_vacancy_endpoints import identify_vacancy
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--endpoint',choices=['initial','final'],default='initial')
    parser.add_argument('--job',action='append',default=[]);args=parser.parse_args();endpoint=args.endpoint
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    out=ROOT/'results/dedicated_endpoint_audits'/stamp;out.mkdir(parents=True);reports=[]
    cases=[('Li2O_charged_endpoints_P40_v2_20261105','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
        ROOT/'deployment/Li2O_2x2x2_charged_endpoints_v1/perfect_reference_POSCAR'),
        ('Li3N_cross_orbit_endpoints_P40_v1_20261105','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
        ROOT/'deployment/Li3N_cross_orbit_endpoints_v1/perfect_reference_POSCAR'),
        ('Li3N_basal_tight_endpoints_P40_v1_20261105','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
         ROOT/'deployment/Li3N_basal_tight_endpoints_v1/perfect_reference_POSCAR'),
        ('Li3N_direct_vertical_endpoints_V100_v1_20261105','compute@<GPU_NODE_V100>','<V100_ROOT>/sei_inverse_design',
         ['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes'],
         ROOT/'deployment/Li3N_direct_basal_vertical_v1/perfect_reference_POSCAR'),
        ('Li2S_3x3x3_size_GPU_LF_v2_20261105','compute@<GPU_NODE_V100>','<V100_ROOT>/sei_inverse_design',
         ['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes'],
         ROOT/'campaigns/diffusion_size_v1/Li2S_3x3x3_VLi_minus1_LF_v2/perfect_reference_POSCAR'),
        ('Li2O_strict_parent_endpoints_P40_v1_20261106','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
         ROOT/'deployment/Li2O_strict_parent_endpoints_v1/perfect_reference_POSCAR'),
        ('Li3N_cross_endpoint_refinement_P40_v1_20261107','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
         ROOT/'deployment/Li3N_cross_endpoint_refinement_v1/perfect_reference_POSCAR'),
        ('LiF_tight_endpoints_P40_v1_20261107','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
         ROOT/'deployment/LiF_tight_endpoints_v1/perfect_reference_POSCAR')]
    if endpoint=='initial':
        cases.append(('beta_Li3N_charged_initial_relax_P40_v1_20261107','aiuser@<GPU_NODE_P40>',
                      '<P40_ROOT>/sei_inverse_design',[],ROOT/'deployment/beta_Li3N_charged_initial_relax_v1/perfect_reference_POSCAR'))
    else:
        cases.append(('beta_Li3N_charged_final_relax_P40_v1_20261108','aiuser@<GPU_NODE_P40>',
                      '<P40_ROOT>/sei_inverse_design',[],ROOT/'deployment/beta_Li3N_charged_final_relax_v1/perfect_reference_POSCAR'))
    for job,host,remote,options,perfect in cases:
        if args.job and job not in args.job:continue
        folder=out/job;folder.mkdir()
        for name in [endpoint+'_raw.zip','partial_result.json','provenance.json']:
            subprocess.run(['scp',*options,'-o','BatchMode=yes',host+':'+remote+'/queue/'+job+'/'+name,str(folder/name)],check=True)
        provenance=json.loads((folder/'provenance.json').read_text());package=provenance['package'];meta=package['metadata']
        if job in ['Li3N_direct_vertical_endpoints_V100_v1_20261105','Li2O_strict_parent_endpoints_P40_v1_20261106',
                   'Li3N_cross_endpoint_refinement_P40_v1_20261107','LiF_tight_endpoints_P40_v1_20261107',
                   'beta_Li3N_charged_initial_relax_P40_v1_20261107','beta_Li3N_charged_final_relax_P40_v1_20261108']:
            frozen=perfect.parent/'manifest.json'
            if package!=json.loads(frozen.read_text()):raise ValueError('Executed direct-vertical package differs from retained manifest')
        if package.get('expected_PAW_sha256') and provenance['PAW_sha256']!=package['expected_PAW_sha256']:raise ValueError('Actual private PAW bytes differ from the fixed contract')
        row=next(r for r in json.loads((folder/'partial_result.json').read_text())['results'] if r['endpoint']==endpoint)
        if 'perfect_reference_POSCAR' in package['files'] and hashlib.sha256(perfect.read_bytes()).hexdigest()!=package['files']['perfect_reference_POSCAR']:
            raise ValueError('Perfect vacancy reference differs from executed package')
        reference=Structure.from_file(perfect)
        with zipfile.ZipFile(folder/(endpoint+'_raw.zip')) as z,tempfile.TemporaryDirectory() as tmp:
            require_normal_gpu_termination(z.read('OUTCAR'),z.read('vasp.stdout'))
            xml=z.read('vasprun.xml')
            if hashlib.sha256(xml).hexdigest()!=row['XML_sha256']:raise ValueError('Closed XML/report fingerprint differs')
            input_encoding_proofs={}
            for name in ['POSCAR','INCAR','KPOINTS']:
                if hashlib.sha256(z.read(name)).hexdigest()!=package['files'][endpoint+'/'+name]:
                    input_encoding_proofs[name]=require_recorded_LF_input(name,(perfect.parent/endpoint/name).read_bytes(),
                        z.read(name),package['files'][endpoint+'/'+name],json.loads(z.read('input_text_encoding.json')))
            path=Path(tmp);(path/'vasprun.xml').write_bytes(xml);quantum=charge_and_result(path)
            if quantum['charge_e']!=meta['charge_e'] or quantum['NELECT']!=meta['NELECT']:
                raise ValueError('Actual charge/electron count differs')
            current=Poscar.from_str(z.read('CONTCAR').decode()).structure
            if hashlib.sha256(z.read('CONTCAR')).hexdigest()!=row['CONTCAR_sha256']:raise ValueError('Closed final structure/report fingerprint differs')
            actual_atoms=read(path/'vasprun.xml',format='vasp-xml')
            if actual_atoms.get_chemical_symbols()!=[site.specie.symbol for site in current] or not np.allclose(actual_atoms.cell.array,current.lattice.matrix,atol=1e-7,rtol=0):raise ValueError('Actual XML/final structure identity or cell differs')
            _,distance=find_mic(actual_atoms.positions-current.cart_coords,actual_atoms.cell,pbc=True)
            if max(distance)>1e-6:raise ValueError('Actual XML/final positions differ')
            if len(current)!=meta['atoms'] or len(reference)-len(current)!=1:raise ValueError('Wrong endpoint atom count')
            audit=identify_vacancy(reference,current)
            fmax=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max())
            stress=quantum['stress_VASP_kbar']*.1
            if not np.isfinite(fmax) or not np.isfinite(stress).all():raise ValueError('Nonfinite quantum derivatives')
            if 'forces_eV_A' in row and not np.allclose(quantum['forces_eV_A'],row['forces_eV_A'],atol=1e-7,rtol=0):raise ValueError('Reported forces differ')
            if 'stress_VASP_compressive_GPa' in row and not np.allclose(stress,row['stress_VASP_compressive_GPa'],atol=1e-7,rtol=0):raise ValueError('Reported stress differs')
            if abs(fmax-row['max_force_eV_A'])>1e-7 or abs(quantum['energy_eV']-row['energy_eV'])>1e-7:
                raise ValueError('Reported quantum derivatives/energy differ')
            single_final=job=='beta_Li3N_charged_final_relax_P40_v1_20261108'
            expected=meta['vacancy_site_in_perfect' if endpoint=='initial' or single_final else 'final_vacancy_site_in_perfect']
            accepted=bool(audit['vacancy_site_in_pristine']==expected and
                audit['Li_assignment_max_A']<=.8 and fmax<=package['force_acceptance_eV_A'])
            report=dict(job=job,endpoint=endpoint,phase=meta['phase'],expected_vacancy_site=expected,
                actual_vacancy_audit=audit,max_force_eV_A=fmax,energy_eV=quantum['energy_eV'],
                charge_e=quantum['charge_e'],NELECT=quantum['NELECT'],endpoint_accepted=accepted,
                stress_VASP_compressive_GPa=stress.tolist(),fixed_cell_endpoint_not_a_zero_pressure_bulk_reference=True,
                actual_XML_and_final_geometry_match=True,
                actual_GPU_runtime_evidence=True,
                recorded_CRLF_only_input_transformations=input_encoding_proofs,
                normal_VASP_termination=True,actual_XML_PAW_signature=paw_signature(xml),actual_PAW_sha256=provenance['PAW_sha256'],
                all_ionic_SCF_steps_converged=True,XML_sha256=row['XML_sha256'],
                raw_archive_sha256=hashlib.sha256((folder/(endpoint+'_raw.zip')).read_bytes()).hexdigest(),
                perfect_reference_sha256=hashlib.sha256(perfect.read_bytes()).hexdigest(),
                paired_endpoint_audited=False,NEB_ready=False,production_transport_admitted=False)
        (folder/'audit.json').write_text(json.dumps(report,indent=2));reports.append(report)
    if not reports:raise ValueError('No enumerated source job selected')
    (out/'summary.json').write_text(json.dumps(dict(created_utc=stamp,endpoints=reports),indent=2))
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),endpoints=[dict(job=r['job'],accepted=r['endpoint_accepted'],
        vacancy=r['actual_vacancy_audit']['vacancy_site_in_pristine'],fmax=r['max_force_eV_A']) for r in reports])))


if __name__=='__main__':main()
