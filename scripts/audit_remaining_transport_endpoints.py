"""Admit only actual closed carbonate/phosphate endpoint outputs, never job state alone."""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import hashlib
import json
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from audit_vacancy_endpoints import identify_vacancy
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--catalog',type=Path,default=ROOT/'results/server_bundles/manifest.json');args=parser.parse_args()
    catalog=json.loads(args.catalog.read_text())
    config=json.loads((ROOT/'campaigns/remaining_transport_classes_v1/manifest.json').read_text())
    rows=[];open_cases=[]
    for record in catalog['archives']:
        if record.get('kind')!='remaining_transport_GPU_endpoint':continue
        path=ROOT/'results/server_bundles'/record['file']
        if sha(path.read_bytes())!=record['sha256']:raise ValueError('Raw archive SHA differs')
        with zipfile.ZipFile(path) as z:
            status_name=next(n for n in z.namelist() if n.endswith('/status.json'));prefix=status_name.rsplit('/',1)[0]+'/'
            state=json.loads(z.read(status_name));case=state['case'];endpoint=state['endpoint']
            if prefix+'completed.json' not in z.namelist():
                open_cases.append(dict(case=case,endpoint=endpoint,observed_stage=state['stage'],closed_raw_present=False));continue
            metadata=next(r for r in config['cases'] if r['case']==case)
            inputs=ROOT/'campaigns/remaining_transport_classes_v1'/case
            for name,digest in metadata['files'].items():
                if sha((inputs/name).read_bytes())!=digest:raise ValueError('Frozen source input differs')
            if state['source_record']!=metadata:raise ValueError('Actual worker package differs')
            names=['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml','completed.json','result.json','GPU_backend.json','paw_metadata.json','vasp.stdout','OUTCAR']
            raw={n:z.read(prefix+n) for n in names}
        for name in ['INCAR','KPOINTS','POSCAR']:
            if sha(raw[name])!=metadata['files'][endpoint+'/'+name]:raise ValueError('Executed endpoint input differs')
        backend=json.loads(raw['GPU_backend.json']);paw=json.loads(raw['paw_metadata.json'])
        if backend['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698' or backend['CPU_fallback_allowed']:raise ValueError('Actual GPU binary differs')
        if b'OpenACC runtime initialized' not in raw['vasp.stdout']:raise ValueError('Missing actual GPU runtime')
        if paw!=json.loads((ROOT/'results/server_snapshots'/metadata['phase']/'paw_metadata.json').read_text()):raise ValueError('Source PAW metadata differs')
        with tempfile.TemporaryDirectory() as tmp:
            leaf=Path(tmp)
            for name in ['vasprun.xml','INCAR']:(leaf/name).write_bytes(raw[name])
            quantum=charge_and_result(leaf);incar=Incar.from_file(leaf/'INCAR')
        if quantum['charge_e']!=-1 or quantum['NELECT']!=metadata['NELECT'] or len(quantum['forces_eV_A'])!=metadata['atoms']:raise ValueError('Actual charged composition differs')
        if incar['ENCUT']!=metadata['ENCUT_eV'] or incar['ISIF']!=2 or incar['ISYM']!=0 or incar['ISPIN']!=1 or incar.get('LHFCALC',False):raise ValueError('Actual endpoint method differs')
        reference=Structure.from_file(inputs/'perfect_reference_POSCAR');initial=Structure.from_file(inputs/endpoint/'POSCAR')
        valences={'Li_sv':3,'C':4,'O':6,'P':5}
        expected_signature=[dict(atomspertype=int(initial.composition['Li' if r['species']=='Li_sv' else r['species']]),
            element='Li' if r['species']=='Li_sv' else r['species'],valence=float(valences[r['species']]),pseudopotential=r['titel']) for r in paw]
        signature=require_same_paw(raw['vasprun.xml'],expected_signature)
        require_normal_gpu_termination(raw['OUTCAR'],raw['vasp.stdout'])
        final=Structure.from_str(raw['CONTCAR'].decode(),fmt='poscar');identity=identify_vacancy(reference,final)
        if initial.species!=final.species:raise ValueError('Endpoint species/order differs')
        tree=ET.fromstring(raw['vasprun.xml']);last=tree.findall('calculation')[-1]
        symbols=[r.findall('c')[0].text.strip() for r in tree.findall("atominfo/array[@name='atoms']/set/rc")]
        if symbols!=[site.specie.symbol for site in initial]:raise ValueError('Actual XML atom order differs')
        actual_mesh=tree.find("kpoints/generation/v[@name='divisions']")
        if actual_mesh is None or list(map(int,actual_mesh.text.split()))!=metadata['kmesh']:raise ValueError('Actual XML mesh differs')
        basis=np.array([[float(v) for v in x.text.split()] for x in last.findall("structure/crystal/varray[@name='basis']/v")])
        positions=np.array([[float(v) for v in x.text.split()] for x in last.findall("structure/varray[@name='positions']/v")])
        delta=positions-final.frac_coords;delta-=np.rint(delta)
        if not np.allclose(basis,final.lattice.matrix,atol=1e-7,rtol=0) or np.max(np.linalg.norm(delta@basis,axis=1))>1e-5:raise ValueError('XML/CONTCAR geometry differs')
        force=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max());saved=json.loads(raw['result.json'])
        if saved['XML_sha256']!=sha(raw['vasprun.xml']) or abs(saved['energy_eV']-quantum['energy_eV'])>1e-7 or abs(saved['max_force_eV_A']-force)>1e-7:raise ValueError('Worker report differs from actual XML')
        expected=metadata['vacancy_site_in_perfect' if endpoint=='initial' else 'final_vacancy_site_in_perfect']
        accepted=bool(force<=.025 and identity['vacancy_site_in_pristine']==expected and identity['Li_assignment_max_A']<.75)
        rows.append(dict(case=case,endpoint=endpoint,endpoint_accepted=accepted,max_force_eV_A=force,
            charge_e=quantum['charge_e'],NELECT=quantum['NELECT'],energy_eV=quantum['energy_eV'],vacancy=identity,expected_vacancy_site=expected,
            raw_archive=record,source_directory=prefix.rstrip('/'),XML_sha256=sha(raw['vasprun.xml']),CONTCAR_sha256=sha(raw['CONTCAR']),
            input_sha256={n:sha(raw[n]) for n in ['POSCAR','INCAR','KPOINTS']},strict_endpoint_force_005_passed=force<=.005,
            PAW_metadata=paw,neutral_parent_scope='original fixed parent, not the later stricter neutral bulk cell',
            actual_XML_PAW_signature=signature,normal_GPU_termination_verified=True,actual_XML_atom_order_and_kmesh_verified=True,
            barrier_eV=None,ionic_conductivity_S_cm=None))
    aliases_path=ROOT/'results/remaining_transport_endpoint_aliases_v1.json';pending_aliases=[]
    if aliases_path.exists():
        aliases=json.loads(aliases_path.read_text())
        if aliases['source_manifest_sha256']!=sha((ROOT/'campaigns/remaining_transport_classes_v1/manifest.json').read_bytes()):raise ValueError('Alias campaign differs')
        actual_rows=list(rows)
        for alias in aliases['aliases']:
            source=next((r for r in actual_rows if r['case']==alias['canonical_case'] and r['endpoint']==alias['canonical_endpoint'] and r['endpoint_accepted']),None)
            if source is None:
                pending_aliases.append(alias);continue
            src=next(r for r in config['cases'] if r['case']==alias['canonical_case'])
            dest=next(r for r in config['cases'] if r['case']==alias['target_case'])
            for key in ['phase','atoms','charge_e','NELECT','ENCUT_eV','kmesh']:
                if src[key]!=dest[key]:raise ValueError('Alias quantum contract differs')
            if src['parent_archive']['sha256']!=dest['parent_archive']['sha256'] or src['files']['perfect_reference_POSCAR']!=dest['files']['perfect_reference_POSCAR']:raise ValueError('Alias parent differs')
            for name in ['POSCAR','INCAR','KPOINTS']:
                expected=dest['files'][alias['target_endpoint']+'/'+name]
                path=ROOT/'campaigns/remaining_transport_classes_v1'/dest['case']/alias['target_endpoint']/name
                if expected!=source['input_sha256'][name] or sha(path.read_bytes())!=expected:raise ValueError('Alias actual input differs')
            expected=dest['vacancy_site_in_perfect' if alias['target_endpoint']=='initial' else 'final_vacancy_site_in_perfect']
            if expected!=source['vacancy']['vacancy_site_in_pristine']:raise ValueError('Alias vacancy differs')
            rows.append(dict(source,case=alias['target_case'],endpoint=alias['target_endpoint'],
                reused_exact_canonical_output=True,independent_new_DFT_label=False,canonical_case=alias['canonical_case'],canonical_endpoint=alias['canonical_endpoint']))
    out=ROOT/'results/remaining_transport_endpoint_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True)
    report=dict(closed_endpoints=rows,unclosed_archives=open_cases,pending_canonical_aliases=pending_aliases,ready_pairs=[],production_transport_admitted=False,
        limitation='Individual original-parent charged endpoint audit. Paired geometry/atom mapping and all NEB force/barrier checks still required; no equilibrium vacancy population or conductivity.')
    (out/'analysis.json').write_text(json.dumps(report,indent=2));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),closed=[dict(case=r['case'],endpoint=r['endpoint'],accepted=r['endpoint_accepted'],force=r['max_force_eV_A'],vacancy=r['vacancy']) for r in rows],unclosed=len(open_cases))))

if __name__=='__main__':main()
