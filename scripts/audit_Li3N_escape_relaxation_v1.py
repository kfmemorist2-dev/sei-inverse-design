"""Audit the two escape relaxations without assuming their resulting vacancy sites."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints
from audit_vacancy_endpoints import identify_vacancy
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from queue_dedicated_DFT_parity import charge_and_result
from audit_LiF_symmetry_generator_outputs import gpu_activity

ROOT=Path(__file__).resolve().parents[1]
JOB='Li3N_escape_negative_endpoint_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--manifest',type=Path,required=True);parser.add_argument('--allow-partial',action='store_true');args=parser.parse_args()
    entry=next(r for r in json.loads(args.manifest.read_text())['checkpoints'] if r['job']==JOB);archive=args.manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256']:raise ValueError('Raw checkpoint transfer differs')
    package=ROOT/'deployment/Li3N_escape_negative_endpoint_v1';config=json.loads((package/'manifest.json').read_text());submission=json.loads((ROOT/'results/Li3N_escape_negative_endpoint_submission.json').read_text())
    if sha((package/'manifest.json').read_bytes())!=submission['package_manifest_sha256']:raise ValueError('Submitted escape package changed')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen escape input changed')
    negative_audit=ROOT/config['metadata']['source_negative_direction_raw_audit']
    if sha(negative_audit.read_bytes())!=config['metadata']['source_negative_direction_raw_audit_sha256']:raise ValueError('Source negative-direction audit changed')
    source=next(r for r in json.loads(negative_audit.read_text())['reports'] if r['case']=='Li3N_refined_endpoint_direction_probe_v1')
    center=next(r for r in source['checks'] if r['endpoint']=='center');reference=Structure.from_file(package/'perfect_reference_POSCAR');reports=[]
    with zipfile.ZipFile(archive) as outer:
        prefix='queue/'+JOB+'/';names=set(outer.namelist());provenance=json.loads(outer.read(prefix+'provenance.json'));backend=json.loads(outer.read(prefix+'backend_approval.json'))
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256'] or not backend['accepted'] or backend['binary_sha256']!='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2':raise ValueError('Actual package/PAW/approved GPU backend changed')
        result_name=prefix+('result.json' if prefix+'result.json' in names else 'partial_result.json')
        rows=json.loads(outer.read(result_name))['results'] if result_name in names else []
        if len({r['endpoint'] for r in rows})!=len(rows):raise ValueError('Duplicate branch results')
        missing=[r['endpoint'] for r in config['records'] if not any(v['endpoint']==r['endpoint'] for v in rows)]
        if missing and not args.allow_partial:raise ValueError('Both complete branches required; use explicit partial mode for a closed subset')
        for spec in config['records']:
            saved=next((r for r in rows if r['endpoint']==spec['endpoint']),None)
            if saved is None:continue
            label=spec['endpoint']
            if saved['source_record']!=spec:raise ValueError('Actual escape seed differs')
            activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID']);raw_bytes=outer.read(prefix+label+'_raw.zip')
            with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
                for name in ['INCAR','KPOINTS','POSCAR']:
                    data=raw.read(name);require_recorded_LF_input(name,(package/label/name).read_bytes(),data,config['files'][label+'/'+name],encoding);(folder/name).write_bytes(data)
                xml=raw.read('vasprun.xml');(folder/'vasprun.xml').write_bytes(xml);(folder/'CONTCAR').write_bytes(raw.read('CONTCAR'))
                if sha(xml)!=saved['XML_sha256'] or sha(raw.read('CONTCAR'))!=saved['CONTCAR_sha256']:raise ValueError('Closed geometry/XML fingerprint differs')
                require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                q=charge_and_result(folder);initial=read(folder/'POSCAR',format='vasp');atoms=read(folder/'vasprun.xml',format='vasp-xml');contcar=read(folder/'CONTCAR',format='vasp')
                if atoms.get_chemical_symbols()!=['Li']*23+['N']*8 or atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or contcar.get_chemical_symbols()!=atoms.get_chemical_symbols() or q['charge_e']!=-1 or q['NELECT']!=110:raise ValueError('Actual charged composition differs')
                for cell in [atoms.cell.array,contcar.cell.array]:
                    if not np.allclose(cell,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Fixed reference lattice changed')
                _,distance=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
                if max(distance)>1e-6:raise ValueError('Actual final XML and CONTCAR differ')
                expected=[dict(atomspertype=23,element='Li',valence=3.,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=8,element='N',valence=5.,pseudopotential='PAW_PBE N 08Apr2002')];signature=require_same_paw(xml,expected)
                incar=Incar.from_file(folder/'INCAR');mesh=Kpoints.from_file(folder/'KPOINTS');tree=ET.fromstring(xml)
                runtime=re.search(r'\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM',raw.read('OUTCAR').decode(errors='replace'))
                if runtime is None or float(runtime.group(1))!=1e-9 or incar['EDIFF']!=1e-9 or incar['ENCUT']!=950 or [incar[k] for k in ['IBRION','ISIF','ISYM','ISPIN']]!=[2,2,0,1] or list(mesh.kpts[0])!=[4,4,3]:raise ValueError('Actual relaxation precision changed')
                if [int(tree.find("parameters//i[@name='"+k+"']").text) for k in ['IBRION','ISIF','ISYM','ISPIN']]!=[2,2,0,1]:raise ValueError('Actual XML relaxation branch changed')
                if tree.find("parameters//i[@name='GGA']").text.strip().upper()!='PE' or any(tree.find("parameters//i[@name='"+k+"']").text.strip().upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual scalar PBE Hamiltonian changed')
                if any(not step.findall('scstep') for step in tree.findall('calculation')):raise ValueError('Empty actual ionic SCF history')
                actual_grid=tree.find("kpoints/generation/v[@name='divisions']")
                if actual_grid is None or list(map(int,actual_grid.text.split()))!=[4,4,3] or float(tree.find("parameters//i[@name='ENMAX']").text)!=950:raise ValueError('Actual XML precision changed')
                force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
                if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/31>.0001:raise ValueError('Nonfinite or incompatible derivative energy semantics')
                if abs(force-saved['max_force_eV_A'])>1e-10 or abs(q['energy_eV']-saved['energy_eV'])>1e-10:raise ValueError('Actual final quantum result differs')
                vacancy=identify_vacancy(reference,Structure.from_file(folder/'CONTCAR'))
                reports.append(dict(branch=label,actual_raw_relaxation_audited=True,energy_eV=q['energy_eV'],max_force_eV_A=force,
                    strict_force_gate_passed=force<=config['force_acceptance_eV_A'],energy_change_from_original_refined_center_eV=q['energy_eV']-center['energy_eV'],
                    vacancy_assignment=vacancy,vacancy_site_interpretation_trusted=vacancy['Li_assignment_max_A']<=.8,
                    actual_XML_PAW_signature=signature,XML_sha256=sha(xml),CONTCAR_sha256=sha(raw.read('CONTCAR')),raw_archive_sha256=sha(raw_bytes),actual_GPU_activity=activity,
                    SCF_all_ionic_steps_verified=True,normal_GPU_termination_verified=True,Hessian_positive_definite_proven=False,stable_phase_proven=False,NEB_pair_admitted=False))
    out=ROOT/'results/nitride_escape_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False)
    report=dict(job=JOB,source_checkpoint=entry,package_manifest_sha256=submission['package_manifest_sha256'],branches=reports,missing_closed_branches=missing,all_branches_closed=not missing,
        source_negative_direction_raw_audit=config['metadata']['source_negative_direction_raw_audit'],branch_vacancy_identity_was_not_assumed=True,
        scope='Two independent escape relaxations, not a forward/reverse NEB pair. Site assignments remain advisory if Li displacements exceed0.8A',
        full_Hessian_verified=False,ionic_conductivity_S_cm=None,analyzer_sha256=sha(Path(__file__).read_bytes()))
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),branches=reports,missing=missing)))

if __name__=='__main__':main()
