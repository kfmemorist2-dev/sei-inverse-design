"""Pure NumPy/ASE raw audit usable offline or on the dedicated metadata controller."""
from pathlib import Path
import argparse
import hashlib
import io
import json
import re
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from queue_dedicated_DFT_parity import charge_and_result
from softmode_curvature_contract import assess_curvature_precision
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
CASE='alpha_Li3N_softmode_precision_v1'
def digest(data):return hashlib.sha256(data).hexdigest()

def audit_job(root,job,archive=None):
    if not re.fullmatch(r'[A-Za-z0-9_]+',job):raise ValueError('Explicit safe queue identity required')
    root=Path(root);package=root/'deployment'/CASE;config_bytes=(package/'manifest.json').read_bytes();config=json.loads(config_bytes)
    expected_metadata=json.loads((root/'results/server_snapshots/Li3N/paw_metadata.json').read_text())
    expected_signature=[dict(atomspertype=3 if row['species']=='Li_sv' else 1,
        element='Li' if row['species']=='Li_sv' else row['species'],
        valence=float(config['metadata']['expected_paw_valence']['Li' if row['species']=='Li_sv' else row['species']]),
        pseudopotential=row['titel']) for row in expected_metadata]
    z=zipfile.ZipFile(archive) if archive else None
    def payload(name):return z.read('queue/'+job+'/'+name) if z else (root/'queue'/job/name).read_bytes()
    try:
        provenance=json.loads(payload('provenance.json'));rows=json.loads(payload('result.json'))['results']
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Actual package/PAW differs')
        if len(rows)!=len(config['records']) or len(rows)!=12:raise ValueError('All twelve unique closed calls required')
        direction=np.asarray(config['metadata']['direction_max_atom_normalized']);scans={};evidence=[];parameters=[]
        for record in config['records']:
            label=record['endpoint'];saved=next(r for r in rows if r['endpoint']==label)
            if saved['source_record']!=record:raise ValueError('Source call specification differs')
            with zipfile.ZipFile(io.BytesIO(payload(label+'_raw.zip'))) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp)
                for name in ['INCAR','POSCAR','KPOINTS']:
                    data=raw.read(name);(folder/name).write_bytes(data)
                    if digest(data)!=config['files'][record['folder']+'/'+name]:raise ValueError('Executed immutable input differs')
                xml=raw.read('vasprun.xml');(folder/'vasprun.xml').write_bytes(xml)
                if digest(xml)!=saved['XML_sha256']:raise ValueError('Actual quantum output fingerprint differs')
                actual_signature=require_same_paw(xml,expected_signature)
                require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                quantum=charge_and_result(folder);tree=ET.fromstring(xml);atoms=read(folder/'vasprun.xml',format='vasp-xml');initial=read(folder/'POSCAR',format='vasp')
                delta=atoms.get_scaled_positions(wrap=False)-initial.get_scaled_positions(wrap=False);delta-=np.rint(delta)
                if len(atoms)!=4 or atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or np.max(np.linalg.norm(delta@initial.cell.array,axis=1))>1e-5:raise ValueError('Actual frozen geometry differs')
                if quantum['charge_e']!=0 or quantum['NELECT']!=14:raise ValueError('Not the neutral original alpha cell')
                fields={line.split('=',1)[0].strip().upper():line.split('=',1)[1].strip().upper() for line in (folder/'INCAR').read_text().splitlines() if '=' in line}
                if fields['GGA']!='PE' or [int(fields[k]) for k in ['IBRION','NSW','ISPIN','ISYM']]!=[-1,0,1,0] or float(fields['EDIFF'])!=1e-9:raise ValueError('Actual scalar static precision differs')
                if any(fields.get(k,'FALSE') in ['TRUE','.TRUE.','T'] for k in ['LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU']):raise ValueError('Different Hamiltonian branch')
                parameters.append({k:v for k,v in fields.items() if k!='ENCUT'})
                cutoff=float(tree.find("parameters//i[@name='ENMAX']").text);input_cutoff=float(tree.find("incar/i[@name='ENCUT']").text)
                mesh=(folder/'KPOINTS').read_text().splitlines()
                if cutoff!=record['ENCUT_eV'] or input_cutoff!=cutoff or float(fields['ENCUT'])!=cutoff or list(map(int,mesh[3].split()))!=record['kmesh'] or not mesh[2].lower().startswith('g') or (len(mesh)>4 and any(float(v) for v in mesh[4].split())):raise ValueError('Actual cutoff/mesh differs')
                if not np.allclose(quantum['forces_eV_A'],saved['forces_eV_A'],atol=1e-8,rtol=0) or abs(quantum['energy_eV']-saved['energy_eV'])>1e-8:raise ValueError('Raw energy/force differs from worker report')
                busy=False
                for sample in json.loads(payload(label+'_GPU_use.json')):
                    values=sample['sample'].strip().split(',')
                    if len(values)==4 and values[0].strip()==provenance['GPU_UUID']:busy|=float(values[1])>256 and float(values[2])>0
                if not busy or b'OpenACC runtime initialized' not in raw.read('vasp.stdout'):raise ValueError('Actual GPU evidence absent')
                free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
                sample=dict(amplitude_A=record['amplitude_A'],energy_eV=quantum['energy_eV'],projected_force_eV_A=float(np.sum(quantum['forces_eV_A']*direction)))
                scans.setdefault(record['setting'],[]).append(sample)
                evidence.append(dict(endpoint=label,XML_sha256=digest(xml),ENCUT_eV=cutoff,kmesh=record['kmesh'],E0_minus_free_energy_eV=quantum['energy_eV']-free,
                    actual_XML_PAW_signature=actual_signature,normal_GPU_termination_verified=True))
        if any(p!=parameters[0] for p in parameters):raise ValueError('Control parameters other than ENCUT/k differ')
        results=assess_curvature_precision(scans,config['metadata'])
        return dict(**results,actual_all_twelve_raw_calls_verified=True,package_manifest_sha256=digest(config_bytes),PAW_sha256=provenance['PAW_sha256'],
            raw_evidence=evidence,raw_result_sha256=digest(payload('result.json')),phase='original_alpha_Li3N',
            limitation='Only this zero-temperature frozen-cell buckling direction and the tested numerical settings. No relaxed phase, full phonon stability, finite-temperature stability, NEB barrier or conductivity.')
    finally:
        if z:z.close()

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--project',type=Path,default=Path(__file__).resolve().parents[1]);parser.add_argument('--job',required=True)
    parser.add_argument('--archive',type=Path);parser.add_argument('--expected-sha256');parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    if args.archive and (not args.expected_sha256 or digest(args.archive.read_bytes())!=args.expected_sha256):raise ValueError('Transferred archive binding required')
    report=audit_job(args.project,args.job,args.archive);args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x') as stream:json.dump(report,stream,indent=2)
    print(json.dumps(report))
