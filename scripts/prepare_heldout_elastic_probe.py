from pathlib import Path
import hashlib
import io
import json
import shutil
import zipfile
import argparse
from ase.io import read,write

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser();p.add_argument('--version',default='v1');args=p.parse_args()
    dest=ROOT/'deployment'/('heldout_elastic_'+args.version);dest.mkdir(exist_ok=True)
    if (dest/'manifest.json').exists():raise RuntimeError('Existing probe package is immutable')
    bundles=ROOT/'results/server_bundles'
    raw=json.loads((bundles/'manifest.json').read_text())
    records=[]
    for phase in ['Li2O','Li3N']:
        qa_path=ROOT/f'results/server_snapshots/{phase}/elastic_QA.json'
        qa=json.loads(qa_path.read_text())
        if not qa['accepted']:raise ValueError('Need accepted displacement QA')
        record=next(r for r in raw['archives'] if r['phase']==phase and not r.get('kind'))
        archive=bundles/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Raw archive mismatch')
        with zipfile.ZipFile(archive) as stream:
            payload=stream.read(f'campaigns/bulk_pilot_v1/{phase}/relax/CONTCAR')
        atoms=read(io.StringIO(payload.decode()),format='vasp')
        target=dest/(phase+'.extxyz');write(target,atoms,format='extxyz')
        records.append(dict(phase=phase,structure_file=target.name,
            structure_file_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
            reference_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),
            DFT_QA_sha256=hashlib.sha256(qa_path.read_bytes()).hexdigest(),
            C_DFT_GPa=qa['Cij_GPa'],properties_DFT=qa['properties'],
            DFT_tensor_halfstep_difference=qa['tensor_relative_displacement_difference'],
            relation='Held out from this LiF/Li2S fine-tune; foundation pretraining overlap unknown'))
    shutil.copy2(ROOT/'sei.py',dest/'sei.py')
    (dest/'manifest.json').write_text(json.dumps(dict(phases=records,
        sei_py_sha256=hashlib.sha256((dest/'sei.py').read_bytes()).hexdigest(),
        delta_engineering_strain=.005,ionic_fmax_eV_A=.001,ionic_steps_max=100,
        screen_limits=dict(relative_tensor=.15,relative_E=.15,relative_B_over_G=.20,max_tensor_asymmetry_GPa=.5),
        scope='Frozen model derivatives vs independently verified native elastic tensors; not MD domain admission'),indent=2))
    print('Prepared two chemically held-out elastic probes')

if __name__=='__main__':main()
