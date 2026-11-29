"""Raw charged starting-geometry precision checks; not relaxed-minimum or barrier convergence."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar,Kpoints
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from audit_LiF_symmetry_generator_outputs import gpu_activity

ROOT=Path(__file__).resolve().parents[1]
JOB='beta_Li3N_charged_precision_controls_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()

def point(raw_bytes,folder,config,spec):
    with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
        leaf=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
        for name in ['POSCAR','INCAR','KPOINTS']:
            data=raw.read(name);require_recorded_LF_input(name,(folder/name).read_bytes(),data,config['files'][spec['folder']+'/'+name],encoding);(leaf/name).write_bytes(data)
        xml=raw.read('vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml);require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
        outcar=raw.read('OUTCAR').decode(errors='replace');runtime=re.search(r'\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM',outcar)
        if runtime is None or float(runtime.group(1))!=1e-8 or 'aborting loop because EDIFF is reached' not in outcar:raise ValueError('Actual SCF stopping criterion or convergence marker differs')
        q=charge_and_result(leaf);initial=read(leaf/'POSCAR',format='vasp');atoms=read(leaf/'vasprun.xml',format='vasp-xml');incar=Incar.from_file(leaf/'INCAR');mesh=Kpoints.from_file(leaf/'KPOINTS')
        if atoms.get_chemical_symbols()!=['Li']*23+['N']*8 or initial.get_chemical_symbols()!=atoms.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or q['charge_e']!=-1 or q['NELECT']!=110:raise ValueError('Actual frozen charged cell/composition differs')
        _,distance=find_mic(atoms.positions-initial.positions,initial.cell,pbc=True)
        if max(distance)>1e-6:raise ValueError('Static geometry changed')
        expected_cut=spec.get('ENCUT_eV',1050);expected_mesh=spec.get('kmesh',[7,7,7])
        if incar['ENCUT']!=expected_cut or incar['EDIFF']!=1e-8 or [incar[k] for k in ['IBRION','NSW','ISPIN','ISYM']]!=[-1,0,1,0] or list(mesh.kpts[0])!=expected_mesh or mesh.style.name!='Gamma' or any(mesh.kpts_shift):raise ValueError('Actual static numerical specification differs')
        tree=ET.fromstring(xml)
        if [int(tree.find("parameters//i[@name='"+key+"']").text) for key in ['IBRION','NSW','ISPIN','ISYM','ISIF']]!=[-1,0,1,0,2]:raise ValueError('Actual XML static branch differs')
        if float(tree.find("parameters//i[@name='ENMAX']").text)!=expected_cut or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=expected_mesh:raise ValueError('Actual XML cutoff/k-grid differs')
        if tree.find("parameters//i[@name='GGA']").text.strip().upper()!='PE' or any(tree.find("parameters//i[@name='"+key+"']").text.strip().upper() not in ['F','FALSE','.FALSE.'] for key in ['LHFCALC','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual scalar PBE Hamiltonian differs')
        if any(not step.findall('scstep') for step in tree.findall('calculation')):raise ValueError('Empty SCF history')
        paw=[dict(atomspertype=23,element='Li',valence=3.,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=8,element='N',valence=5.,pseudopotential='PAW_PBE N 08Apr2002')];require_same_paw(xml,paw)
        free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
        if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all() or not np.isfinite(q['energy_eV']) or abs(q['energy_eV']-free)/31>.0001:raise ValueError('Nonfinite or incompatible energy derivative semantics')
        return dict(energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist(),stress_VASP_compressive_GPa=(q['stress_VASP_kbar']*.1).tolist(),
            XML_sha256=sha(xml),CONTCAR_sha256=sha(raw.read('CONTCAR')),raw_archive_sha256=sha(raw_bytes),actual_XML_PAW_signature=paw,ENCUT_eV=expected_cut,kmesh=expected_mesh,positions_A=atoms.positions.tolist(),cell_A=atoms.cell.array.tolist())

def checkpoint_entry(entry,manifest,package,config,selected=None):
    archive=manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256']:raise ValueError('Checkpoint transfer differs')
    output=[]
    with zipfile.ZipFile(archive) as z:
        prefix='queue/'+entry['job']+'/';provenance=json.loads(z.read(prefix+'provenance.json'));rows=json.loads(z.read(prefix+'result.json'))['results'];backend=json.loads(z.read(prefix+'backend_approval.json'))
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256'] or not backend['accepted'] or backend['binary_sha256']!='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2':raise ValueError('Actual approved backend/PAW/package changed')
        expected=[spec for spec in config['records'] if selected is None or spec['endpoint']==selected]
        if not expected or len({r['endpoint'] for r in rows})!=len(rows) or {r['endpoint'] for r in rows}!={r['endpoint'] for r in config['records']}:raise ValueError('Unique expected closed calls required')
        for spec in expected:
            saved=next(r for r in rows if r['endpoint']==spec['endpoint'])
            if saved['source_record']!=spec:raise ValueError('Actual call contract changed')
            p=point(z.read(prefix+spec['endpoint']+'_raw.zip'),package/spec['folder'],config,spec)
            if p['XML_sha256']!=saved['XML_sha256'] or p['CONTCAR_sha256']!=saved['CONTCAR_sha256'] or abs(p['energy_eV']-saved['energy_eV'])>1e-10 or not np.allclose(p['forces_eV_A'],saved['forces_eV_A'],atol=1e-10,rtol=0):raise ValueError('Actual output/report binding differs')
            p.update(endpoint=spec['endpoint'],actual_GPU_activity=gpu_activity(json.loads(z.read(prefix+spec['endpoint']+'_GPU_use.json')),provenance['GPU_UUID']));output.append(p)
    return output

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--manifest',type=Path);parser.add_argument('--reference-only',action='store_true');args=parser.parse_args()
    if not args.reference_only and args.manifest is None:raise ValueError('Complete controls checkpoint required')
    package=ROOT/'deployment/beta_Li3N_charged_precision_controls_v1';config=json.loads((package/'manifest.json').read_text());submitted=json.loads((ROOT/'results/beta_Li3N_charged_precision_controls_submission.json').read_text())
    if sha((package/'manifest.json').read_bytes())!=submitted['package_manifest_sha256']:raise ValueError('Submitted controls package changed')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen controls input changed')
    source_path=ROOT/config['metadata']['source_capacity_raw_audit']
    if sha(source_path.read_bytes())!=config['metadata']['source_capacity_raw_audit_sha256']:raise ValueError('Source capacity audit changed')
    source=next(r for r in json.loads(source_path.read_text())['reports'] if r['case']=='beta_Li3N_charged_capacity_v1');source_entry=source['source_checkpoint'];matches=[]
    for manifest in (ROOT/'results/dedicated_checkpoints').glob('*/manifest.json'):
        if any(r==source_entry for r in json.loads(manifest.read_text())['checkpoints']):matches.append(manifest)
    if len(matches)!=1:raise ValueError('Unique retained raw reference snapshot required')
    reference_package=ROOT/'deployment/beta_Li3N_charged_capacity_v1';reference_config=json.loads((reference_package/'manifest.json').read_text())
    if sha((reference_package/'manifest.json').read_bytes())!=source['package_manifest_sha256']:raise ValueError('Reference source package changed')
    reference=checkpoint_entry(source_entry,matches[0],reference_package,reference_config,selected='initial_static')[0];controls=[];comparisons=[]
    if not args.reference_only:
        entry=next(r for r in json.loads(args.manifest.read_text())['checkpoints'] if r['job']==JOB);controls=checkpoint_entry(entry,args.manifest,package,config)
        for control in controls:
            if not np.allclose(control['cell_A'],reference['cell_A'],atol=1e-7,rtol=0):raise ValueError('Controls reference different cells')
            _,distance=find_mic(np.array(control['positions_A'])-reference['positions_A'],reference['cell_A'],pbc=True)
            if max(distance)>1e-6:raise ValueError('Controls reference different geometries')
            de=abs(control['energy_eV']-reference['energy_eV'])/31;df=float(np.max(abs(np.array(control['forces_eV_A'])-reference['forces_eV_A'])));ds=float(np.max(abs(np.array(control['stress_VASP_compressive_GPa'])-reference['stress_VASP_compressive_GPa'])))
            accepted=de<=config['metadata']['preliminary_energy_difference_limit_eV_atom'] and df<=config['metadata']['preliminary_force_component_difference_limit_eV_A'] and ds<=config['metadata']['preliminary_stress_component_difference_limit_GPa']
            comparisons.append(dict(endpoint=control['endpoint'],energy_difference_eV_atom=de,maximum_force_component_difference_eV_A=df,maximum_stress_component_difference_GPa=ds,preliminary_starting_geometry_precision_accepted=accepted))
    out=ROOT/'results/beta_charged_precision_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False)
    report=dict(reference_only=args.reference_only,reference=reference,controls=controls,comparisons=comparisons,existing_reference_SCF_reused=1,new_reference_DFT_calculations=0,
        preliminary_starting_geometry_precision_accepted=bool(len(comparisons)==2 and all(r['preliminary_starting_geometry_precision_accepted'] for r in comparisons)),
        relaxed_endpoint_convergence_verified=False,barrier_convergence_verified=False,ionic_conductivity_S_cm=None,training_admitted=False,
        source_manifest_sha256=submitted['package_manifest_sha256'],analyzer_sha256=sha(Path(__file__).read_bytes()),
        scope='Only charged starting-geometry precision, not a relaxed minimum or production transport. Reference-only mode never admits uncomputed controls')
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),reference_only=args.reference_only,controls_audited=len(controls),preliminary_starting_geometry_precision_accepted=report['preliminary_starting_geometry_precision_accepted'])))

if __name__=='__main__':main()
