"""Raw quantum audit shared by LiF and both alpha-nitride frozen controls.

The explicitly requested legacy mode also supports the completed sulfide
control, whose reference is a retained original trajectory rather than a new
reference SCF pair. Neither mode claims a stronger-setting optimized NEB.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import io
import json
import tarfile
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar,Kpoints
from queue_dedicated_DFT_parity import charge_and_result
from frozen_barrier_contract import summarize_pairs

ROOT=Path(__file__).resolve().parents[1]


class Archive:
    def __init__(self,path):
        self.zip=zipfile.is_zipfile(path)
        self.handle=zipfile.ZipFile(path) if self.zip else tarfile.open(path)
        self.names=self.handle.namelist() if self.zip else self.handle.getnames()
    def read(self,name):
        if self.zip:return self.handle.read(name)
        member=self.handle.getmember(name)
        if not member.isfile():raise ValueError('Only regular archived files may be read')
        return self.handle.extractfile(member).read()
    def close(self):self.handle.close()


def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--expected-sha256',required=True);p.add_argument('--allow-cached-source-reference',action='store_true')
    p.add_argument('--output-directory',type=Path,help='Keep an independent audit outside the default results tree')
    args=p.parse_args()
    digest=hashlib.sha256(args.archive.read_bytes()).hexdigest()
    if digest!=args.expected_sha256:raise ValueError('Scientific checkpoint transfer differs')
    outer=Archive(args.archive)
    try:
        prov_names=[n for n in outer.names if n.endswith('/provenance.json')]
        if len(prov_names)!=1:raise ValueError('One closed-job provenance required')
        prefix=prov_names[0][:-len('provenance.json')]
        provenance=json.loads(outer.read(prefix+'provenance.json'));package=provenance['package'];meta=package['metadata']
        if package['calculation_kind']!='static_path_convergence':raise ValueError('Not an admitted frozen-static task')
        folder=ROOT/'deployment'/meta['case']
        if folder.parent!=ROOT/'deployment':raise ValueError('Unsafe package identity')
        local=json.loads((folder/'manifest.json').read_text())
        if package!=local:raise ValueError('Executed frozen package differs from retained input')
        if package.get('expected_PAW_sha256') and provenance['PAW_sha256']!=package['expected_PAW_sha256']:
            raise ValueError('Frozen controls changed the original path PAW bytes')
        result_name=prefix+'result.json' if prefix+'result.json' in outer.names else prefix+'partial_result.json'
        result=json.loads(outer.read(result_name));records={};audit=[];positions={};shared_incar=None
        for row in result['results']:
            label=row['endpoint'];spec=next(r for r in package['records'] if r['endpoint']==label)
            if label in records:raise ValueError('Duplicate closed quantum call')
            if row['calculation_kind']!='static_path_convergence':raise ValueError('A purported frozen call changed calculation kind')
            with zipfile.ZipFile(io.BytesIO(outer.read(prefix+label+'_raw.zip'))) as raw,tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['vasprun.xml','INCAR','KPOINTS','POSCAR']:
                    payload=raw.read(name);(leaf/name).write_bytes(payload)
                    expected=row['XML_sha256'] if name=='vasprun.xml' else package['files'][spec['folder']+'/'+name]
                    if hashlib.sha256(payload).hexdigest()!=expected:raise ValueError('Executed frozen input/output changed')
                quantum=charge_and_result(leaf);atoms=read(leaf/'vasprun.xml',format='vasp-xml');initial=read(leaf/'POSCAR',format='vasp')
                types=ET.parse(leaf/'vasprun.xml').getroot().find("atominfo/array[@name='atomtypes']")
                fields=[value.text.strip() for value in types.findall('field')]
                actual_valence={values[fields.index('element')].text.strip():float(values[fields.index('valence')].text)
                    for values in [entry.findall('c') for entry in types.findall('set/rc')]}
                if actual_valence!=meta['expected_paw_valence']:raise ValueError('Actual per-element PAW valence differs')
                if quantum['charge_e']!=meta['charge_e'] or quantum['NELECT']!=meta['NELECT'] or len(atoms)!=meta['atoms']:raise ValueError('Wrong actual charge or composition')
                if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Frozen atomic identity/cell changed')
                _,distance=find_mic(atoms.positions-initial.positions,atoms.cell,pbc=True)
                if max(distance)>1e-6:raise ValueError('A frozen geometry moved')
                if spec['geometry'] in positions:
                    reference=positions[spec['geometry']]
                    _,distance=find_mic(atoms.positions-reference.positions,reference.cell,pbc=True)
                    if max(distance)>1e-7 or not np.allclose(atoms.cell.array,reference.cell.array,atol=1e-8,rtol=0):raise ValueError('Numerical checks used different frozen geometries')
                else:positions[spec['geometry']]=atoms
                incar=Incar.from_file(leaf/'INCAR');kpoint=Kpoints.from_file(leaf/'KPOINTS')
                common={key:value for key,value in dict(incar).items() if key not in ['ENCUT','SYSTEM']}
                if shared_incar is None:shared_incar=common
                elif shared_incar!=common:raise ValueError('Frozen numerical settings also changed other INCAR parameters')
                if incar['ENCUT']!=spec['ENCUT_eV'] or list(kpoint.kpts[0])!=spec['kmesh'] or kpoint.style.name!='Gamma' or any(kpoint.kpts_shift):raise ValueError('Actual numerical setting differs')
                if incar['IBRION']!=-1 or incar['NSW']!=0 or incar.get('LHFCALC',False) or incar['ISPIN']!=1 or str(incar.get('GGA','')).upper()!='PE':raise ValueError('Actual static PBE workflow differs')
                if abs(quantum['energy_eV']-row['energy_eV'])>1e-7:raise ValueError('Reported energy differs from actual XML')
                maximum=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max())
                if abs(maximum-row['max_force_eV_A'])>1e-7:raise ValueError('Reported force maximum differs from actual XML')
                if 'forces_eV_A' in row and not np.allclose(quantum['forces_eV_A'],row['forces_eV_A'],atol=1e-7,rtol=0):raise ValueError('Reported force array differs')
                if 'stress_VASP_compressive_GPa' in row and not np.allclose(quantum['stress_VASP_kbar']*.1,row['stress_VASP_compressive_GPa'],atol=1e-7,rtol=0):raise ValueError('Reported stress differs')
                if not np.isfinite(quantum['forces_eV_A']).all() or not np.isfinite(quantum['stress_VASP_kbar']).all():raise ValueError('Nonfinite quantum derivatives')
                if b'OpenACC runtime initialized' not in raw.read('vasp.stdout'):raise ValueError('Actual GPU runtime evidence absent')
                records[label]=dict(energy_eV=quantum['energy_eV'])
                audit.append(dict(endpoint=label,setting=spec['setting'],geometry=spec['geometry'],ENCUT_eV=spec['ENCUT_eV'],kmesh=spec['kmesh'],
                    XML_sha256=row['XML_sha256'],actual_NELECT=quantum['NELECT'],actual_charge_e=quantum['charge_e'],
                    actual_PAW_valence=actual_valence,
                    actual_max_force_eV_A=maximum,all_SCF_steps_passed=True))
        if set(positions)=={'initial','saddle'}:
            a,b=positions['initial'],positions['saddle']
            if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-8,rtol=0):raise ValueError('Initial and saddle differ in atomic identities or fixed cell')
        cached=None;reference_details=None
        if not any(r['setting']=='reference' for r in package['records']):
            if not args.allow_cached_source_reference or meta['case']!='Li2S_frozen_path_convergence_v1':raise ValueError('Fresh reference required unless explicitly auditing the legacy sulfide control')
            original=meta['source_archive'];source_path=ROOT/'results/server_bundles'/original['file']
            if hashlib.sha256(source_path.read_bytes()).hexdigest()!=original['sha256']:raise ValueError('Cached source archive differs')
            with zipfile.ZipFile(source_path) as z:
                marker='/neb_attempt_'+str(meta['original_neb_job'])+'_r0/'
                trajectory_name=next(n for n in z.namelist() if marker in n and n.endswith('/climb.traj'))
                payload=z.read(trajectory_name)
                if hashlib.sha256(payload).hexdigest()!=meta['source_trajectory_sha256']:raise ValueError('Cached reference path differs')
                images=read(io.BytesIO(payload),format='traj',index='-7:');i,j=meta['reference_geometry_indices']
                cached=float(images[j].get_potential_energy()-images[i].get_potential_energy())
                if abs(cached-meta['reference_pilot_barrier_eV'])>1e-7:raise ValueError('Cached source reference energy differs')
                for label,index in [('initial',i),('saddle',j)]:
                    _,distance=find_mic(positions[label].positions-images[index].positions,images[index].cell,pbc=True)
                    if max(distance)>1e-7:raise ValueError('Legacy frozen geometry differs from cached reference')
                reference_details=dict(source_archive=original,trajectory_sha256=meta['source_trajectory_sha256'],fresh_reference_SCF_pair=False)
        target=meta.get('frozen_difference_target_eV',meta.get('convergence_target_frozen_energy_difference_eV'))
        report=summarize_pairs(records,package['records'],target,meta['reference_pilot_barrier_eV'],cached)
        report.update(case=meta['case'],source_checkpoint_sha256=digest,actual_PAW_sha256=provenance['PAW_sha256'],raw_quantum_checks=audit,
            common_INCAR_parameters_other_than_ENCUT=shared_incar,
            cached_reference_provenance=reference_details,source_package_manifest_sha256=hashlib.sha256((folder/'manifest.json').read_bytes()).hexdigest())
        output=args.output_directory or ROOT/'results/frozen_barrier_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')/meta['case']
        output=output.resolve()
        output.mkdir(parents=True)
        report['source_archive_queue_prefix']=prefix
        (output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps(dict(output=str(output.relative_to(ROOT)),**{k:v for k,v in report.items() if k not in ['raw_quantum_checks','cached_reference_provenance']})))
    finally:outer.close()


if __name__=='__main__':main()
