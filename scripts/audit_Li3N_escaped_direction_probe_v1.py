"""Independent raw audit of the five charged direction calls and beta capacity SCF."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,tempfile,zipfile,re
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar,Kpoints
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from queue_dedicated_DFT_parity import charge_and_result
from audit_LiF_symmetry_generator_outputs import gpu_activity

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path,required=True);args=p.parse_args()
    records=json.loads(args.manifest.read_text())['checkpoints'];reports=[]
    choices=[('Li3N_escaped_direction_probe_V100_v1_20261108','Li3N_escaped_direction_probe_v1','results/Li3N_escaped_direction_probe_submission_v1.json')]
    for job,case,submission_file in choices:
        entry=next(r for r in records if r['job']==job);archive=args.manifest.parent/entry['local_file']
        if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256']:raise ValueError('Transferred snapshot differs')
        package=ROOT/'deployment'/case;config=json.loads((package/'manifest.json').read_text());submission=json.loads((ROOT/submission_file).read_text())
        submitted_digest=submission['package_manifest_sha256']
        if sha((package/'manifest.json').read_bytes())!=submitted_digest:raise ValueError('Submitted static package changed')
        for name,digest in config['files'].items():
            if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen static source changed')
        source_audit=ROOT/config['metadata']['source_escape_audit']
        if sha(source_audit.read_bytes())!=config['metadata']['source_escape_audit_sha256']:raise ValueError('Source escape audit changed')
        source=read(package/'source_escape.xml',format='vasp-xml')
        if sha((package/'source_escape.xml').read_bytes())!=config['metadata']['source_XML_sha256']:raise ValueError('Source actual escaped XML changed')
        direction=np.asarray(config['metadata']['direction_max_atom_normalized'])
        for spec in config['records']:
            seed=read(package/spec['folder']/'POSCAR',format='vasp')
            expected=source.positions+spec['amplitude_A']*direction
            _,distance=find_mic(seed.positions-expected,source.cell,pbc=True)
            if max(distance)>1e-7 or not np.allclose(seed.cell.array,source.cell.array,atol=1e-7,rtol=0):raise ValueError('Displaced input is not source plus recorded direction')
        with zipfile.ZipFile(archive) as outer:
            prefix='queue/'+job+'/';provenance=json.loads(outer.read(prefix+'provenance.json'));rows=json.loads(outer.read(prefix+'result.json'))['results']
            backend=json.loads(outer.read(prefix+'backend_approval.json'))
            state=json.loads(outer.read(prefix+'status.json'))
            if sha(outer.read(prefix+'executed_script.py'))!=submission['worker_sha256'] or state['CPU_scientific_fallback'] or state['physical_gpu']!=2 or state['GPU_UUID']!=provenance['GPU_UUID'] or provenance['environment']['CUDA_VISIBLE_DEVICES']!=provenance['GPU_UUID']:raise ValueError('Actual executed worker/GPU placement differs')
            if not backend['accepted'] or backend['binary_sha256']!='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2':raise ValueError('Unapproved dedicated GPU backend')
            if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Executed package/private PAW changed')
            if len(rows)!=len(config['records']) or len({r['endpoint'] for r in rows})!=len(rows):raise ValueError('All unique actual calls required')
            checks=[]
            for spec in config['records']:
                label=spec['endpoint'];saved=next(r for r in rows if r['endpoint']==label)
                if saved['source_record']!=spec:raise ValueError('Actual call identity changed')
                activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
                raw_data=outer.read(prefix+label+'_raw.zip')
                with zipfile.ZipFile(io.BytesIO(raw_data)) as raw,tempfile.TemporaryDirectory() as tmp:
                    folder=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
                    for name in ['INCAR','POSCAR','KPOINTS']:
                        source=(package/spec['folder']/name).read_bytes();executed=raw.read(name)
                        require_recorded_LF_input(name,source,executed,config['files'][spec['folder']+'/'+name],encoding);(folder/name).write_bytes(executed)
                    xml=raw.read('vasprun.xml');(folder/'vasprun.xml').write_bytes(xml)
                    if sha(xml)!=saved['XML_sha256'] or sha(raw.read('CONTCAR'))!=saved['CONTCAR_sha256']:raise ValueError('Actual raw output/report hash differs')
                    require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                    if b'aborting loop because EDIFF is reached' not in raw.read('OUTCAR'):raise ValueError('Explicit SCF convergence marker absent')
                    q=charge_and_result(folder);incar=Incar.from_file(folder/'INCAR');mesh=Kpoints.from_file(folder/'KPOINTS')
                    initial=read(folder/'POSCAR',format='vasp');atoms=read(folder/'vasprun.xml',format='vasp-xml')
                    if initial.get_chemical_symbols()!=['Li']*23+['N']*8 or atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual ordered cell/composition changed')
                    _,distance=find_mic(atoms.positions-initial.positions,initial.cell,pbc=True)
                    if max(distance)>1e-6 or q['charge_e']!=-1 or q['NELECT']!=110:raise ValueError('Actual static geometry/quantum state changed')
                    expected=[dict(atomspertype=23,element='Li',valence=3.,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=8,element='N',valence=5.,pseudopotential='PAW_PBE N 08Apr2002')]
                    signature=require_same_paw(xml,expected);tree=ET.fromstring(xml)
                    def parameter(name):
                        node=tree.find("parameters//i[@name='"+name+"']")
                        if node is None:raise ValueError('Actual XML parameter absent '+name)
                        return node.text.strip()
                    if [int(parameter(k)) for k in ['IBRION','NSW','ISPIN','ISYM']]!=[-1,0,1,0] or parameter('GGA').upper()!='PE':raise ValueError('Actual Hamiltonian/static branch changed')
                    for key in ['LHFCALC','LSORBIT','LNONCOLLINEAR']:
                        if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian branch changed')
                    # This VASP XML formats EDIFF at eight decimal places:1e-9 is printed as zero.
                    # Check the runtime OUTCAR stopping criterion rather than mistaking display rounding for a changed tolerance.
                    runtime_ediff=re.search(r'\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM',raw.read('OUTCAR').decode(errors='replace'))
                    if runtime_ediff is None or float(runtime_ediff.group(1))!=float(incar['EDIFF']) or float(parameter('ENMAX'))!=incar['ENCUT']:raise ValueError('Actual runtime precision changed')
                    if list(mesh.kpts[0])!=config['metadata']['kmesh'] or mesh.style.name!='Gamma' or any(mesh.kpts_shift):raise ValueError('Frozen k-grid changed')
                    actual_grid=tree.find("kpoints/generation/v[@name='divisions']")
                    if actual_grid is None or list(map(int,actual_grid.text.split()))!=config['metadata']['kmesh']:raise ValueError('Actual XML k-grid changed')
                    free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
                    if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/31>.0001:raise ValueError('Finite energy/force derivative semantics not accepted')
                    if abs(q['energy_eV']-saved['energy_eV'])>1e-10 or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-10,rtol=0):raise ValueError('Actual E/F and report differ')
                    check=dict(endpoint=label,energy_eV=q['energy_eV'],max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),XML_sha256=sha(xml),raw_archive_sha256=sha(raw_data),actual_XML_PAW_signature=signature,actual_GPU_activity=activity,actual_static_raw_audit_passed=True,actual_EDIFF_from_runtime_OUTCAR=float(runtime_ediff.group(1)),XML_EDIFF_display_value=parameter('EDIFF'))
                    if 'amplitude_A' in spec:check.update(amplitude_A=spec['amplitude_A'],projected_force_eV_A=float(np.sum(q['forces_eV_A']*np.array(config['metadata']['direction_max_atom_normalized']))))
                    checks.append(check)
        report=dict(job=job,case=case,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),source_checkpoint=entry,approved_actual_GPU_binary_sha256=backend['binary_sha256'],all_expected_static_calls_raw_verified=True,checks=checks,kinetic_network_verified=False,full_Hessian_verified=False,ionic_conductivity_S_cm=None)
        if len(checks)==5:
            center=next(c for c in checks if c['amplitude_A']==0);curves=[]
            for amplitude in config['metadata']['probe_amplitudes_A']:
                minus=next(c for c in checks if c['amplitude_A']==-amplitude);plus=next(c for c in checks if c['amplitude_A']==amplitude)
                de_minus=minus['energy_eV']-center['energy_eV'];de_plus=plus['energy_eV']-center['energy_eV']
                curves.append(dict(amplitude_A=amplitude,minus_delta_E_eV=de_minus,plus_delta_E_eV=de_plus,
                    energy_curvature_eV_A2=(de_minus+de_plus)/amplitude**2,
                    force_curvature_eV_A2=-(plus['projected_force_eV_A']-minus['projected_force_eV_A'])/(2*amplitude),
                    both_displacements_lower_than_center=de_minus<0 and de_plus<0,
                    outward_projected_forces=minus['projected_force_eV_A']<0 and plus['projected_force_eV_A']>0))
            negative=all(c['both_displacements_lower_than_center'] and c['outward_projected_forces'] and c['energy_curvature_eV_A2']<0 and c['force_curvature_eV_A2']<0 for c in curves)
            report.update(curvatures=curves,finite_sampled_negative_direction_observed=negative,center_energy_change_from_source_escape_eV=center['energy_eV']-config['metadata']['source_energy_eV'],
                endpoint_local_minimum_admitted=False,forward_activation_energy_eV=None,
                scope='Actual escaped charged endpoint tested only along the prior negative direction at two smaller amplitudes; no full Hessian, size convergence or stable-state transport admitted')
        else:report.update(charged_capacity_SCF_succeeded=True,endpoint_relaxation_performed=False,charged_numerical_convergence_verified=False,scope='One full-occupancy ideal-beta charged capacity SCF; large unrelaxed force is not a failed bulk-parent gate')
        reports.append(report)
    out=ROOT/'results/nitride_static_followup_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(dict(reports=reports,analyzer_sha256=sha(Path(__file__).read_bytes())),indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),results=[dict(job=r['job'],raw_verified=r['all_expected_static_calls_raw_verified'],curvatures=r.get('curvatures'),negative_direction=r.get('finite_sampled_negative_direction_observed')) for r in reports])))

if __name__=='__main__':main()
