"""Audit one closed alpha static point; full twelve-call precision remains separate."""
from pathlib import Path
import argparse
import hashlib
import io
import json
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination

ROOT = Path(__file__).resolve().parents[1]
JOB = 'alpha_Li3N_softmode_precision_V100_v1_20261106'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--checkpoint-manifest', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--endpoint', choices=[f'{setting}_{point}' for setting in ['reference','cutoff','kfine','joint'] for point in ['center','minus','plus']], default='reference_center')
    args = parser.parse_args()
    entry = next(r for r in json.loads(args.checkpoint_manifest.read_text())['checkpoints'] if r['job'] == JOB)
    archive = args.checkpoint_manifest.parent/entry['local_file']
    if archive.stat().st_size != entry['bytes'] or sha(archive.read_bytes()) != entry['sha256']:
        raise ValueError('Transferred checkpoint differs')
    package = ROOT/'deployment/alpha_Li3N_softmode_precision_v1'
    config = json.loads((package/'manifest.json').read_text())
    label = args.endpoint
    record = next(r for r in config['records'] if r['endpoint'] == label)
    prefix = 'queue/'+JOB+'/'
    with zipfile.ZipFile(archive) as z:
        provenance = json.loads(z.read(prefix+'provenance.json'))
        rows = json.loads(z.read(prefix+'partial_result.json'))['results']
        saved = next(r for r in rows if r['endpoint'] == label)
        if provenance['package'] != config or provenance['PAW_sha256'] != config['expected_PAW_sha256'] or saved['source_record'] != record:
            raise ValueError('Executed package or PAW differs')
        samples = json.loads(z.read(prefix+label+'_GPU_use.json'))
        with zipfile.ZipFile(io.BytesIO(z.read(prefix+label+'_raw.zip'))) as raw, tempfile.TemporaryDirectory() as tmp:
            leaf = Path(tmp)
            for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:
                (leaf/name).write_bytes(raw.read(name))
            for name in ['POSCAR','INCAR','KPOINTS']:
                if sha(raw.read(name)) != config['files'][label+'/'+name]:
                    raise ValueError('Actual frozen input differs')
            if sha(raw.read('vasprun.xml')) != saved['XML_sha256'] or sha(raw.read('CONTCAR')) != saved['CONTCAR_sha256']:
                raise ValueError('Raw output binding differs')
            if b'OpenACC runtime initialized' not in raw.read('vasp.stdout'):
                raise ValueError('Actual GPU runtime absent')
            require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
            expected_metadata_path=ROOT/'results/server_snapshots/Li3N/paw_metadata.json'
            expected_metadata=json.loads(expected_metadata_path.read_text())
            expected_signature=[dict(atomspertype=3 if row['species']=='Li_sv' else 1,
                element='Li' if row['species']=='Li_sv' else row['species'],
                valence=float(config['metadata']['expected_paw_valence']['Li' if row['species']=='Li_sv' else row['species']]),
                pseudopotential=row['titel']) for row in expected_metadata]
            actual_signature=require_same_paw(raw.read('vasprun.xml'),expected_signature)
            q = charge_and_result(leaf)
            initial = read(leaf/'POSCAR',format='vasp')
            final = read(leaf/'vasprun.xml',format='vasp-xml')
            contcar = read(leaf/'CONTCAR',format='vasp')
            for atoms in [final,contcar]:
                delta = atoms.get_scaled_positions(wrap=False)-initial.get_scaled_positions(wrap=False)
                delta -= np.rint(delta)
                if len(atoms) != 4 or atoms.get_chemical_symbols() != initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or np.max(np.linalg.norm(delta@initial.cell.array,axis=1)) > 1e-5:
                    raise ValueError('Actual frozen geometry changed')
            tree = ET.fromstring(raw.read('vasprun.xml'))
            if float(tree.find("parameters//i[@name='ENMAX']").text) != record['ENCUT_eV'] or q['charge_e'] != 0 or q['NELECT'] != 14:
                raise ValueError('Actual quantum parameters differ')
            if abs(q['energy_eV']-saved['energy_eV']) > 1e-8 or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-8,rtol=0):
                raise ValueError('Actual energy or force differs')
    busy = False
    for sample in samples:
        values = sample['sample'].strip().split(',')
        if len(values) == 4 and values[0].strip() == provenance['GPU_UUID']:
            busy |= float(values[1]) > 256 and float(values[2]) > 0
    if not busy:
        raise ValueError('Actual GPU activity absent')
    main_scan = json.loads((ROOT/'results/alpha_softmode_GPU_v1_analysis/report.json').read_text())
    main_point = next(r for r in main_scan['rows'] if r['amplitude_A'] == record['amplitude_A']) if record['setting']=='reference' else None
    direction=np.asarray(config['metadata']['direction_max_atom_normalized'])
    projection=float(np.sum(q['forces_eV_A']*direction))
    report = dict(point_raw_audit_passed=True,endpoint=label,setting=record['setting'],amplitude_A=record['amplitude_A'],closed_calls_observed=len(rows),required_calls=12,
        energy_eV=q['energy_eV'],max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),
        V100_minus_main_matching_point_energy_eV=q['energy_eV']-main_point['energy_eV'] if main_point else None,projected_force_eV_A=projection,
        V100_minus_main_matching_projected_force_eV_A=projection-main_point['projected_force_eV_A'] if main_point else None,
        XML_sha256=saved['XML_sha256'],checkpoint_sha256=entry['sha256'],GPU_UUID=provenance['GPU_UUID'],
        all_SCF_steps_passed=True,neutral_atoms=4,NELECT=14,ENCUT_eV=record['ENCUT_eV'],kmesh=record['kmesh'],
        actual_XML_PAW_signature=actual_signature,normal_GPU_VASP_termination_verified=True,
        expected_PAW_metadata_sha256=sha(expected_metadata_path.read_bytes()),
        executed_analyzer_sha256=sha(Path(__file__).read_bytes()),
        precision_curvature_accepted=None,relaxed_phase_admitted=False,phonon_stability_verified=False,
        limitation='One closed frozen point audited here; all twelve calls remain required for full precision curvature admission.')
    if main_point:report['reference_point_raw_audit_passed']=True
    if label=='reference_center':
        report.update(reference_center_raw_audit_passed=True,V100_minus_main_center_energy_eV=q['energy_eV']-main_point['energy_eV'])
    args.output.mkdir(parents=True,exist_ok=False)
    (args.output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (args.output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(report))


if __name__ == '__main__':
    main()
