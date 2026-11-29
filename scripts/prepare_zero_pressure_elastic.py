"""Prepare neutral DFT-relaxed geometry inputs, retaining archive provenance."""
from pathlib import Path
import hashlib
import io
import json
import shutil
import zipfile
from ase.io import read,write

ROOT=Path(__file__).resolve().parents[1]

def main():
    package=ROOT/'deployment/zero_pressure_elastic_v1';package.mkdir(exist_ok=False)
    phases=[]
    for phase in ['LiF','Li2S','Li2O','Li3N','Ag2S','AgF','Li2CO3','Li3PO4']:
        archive=ROOT/'results/server_bundles'/(phase+'_20261104T213133Z.zip')
        member='campaigns/bulk_pilot_v1/'+phase+'/relax/CONTCAR'
        with zipfile.ZipFile(archive) as z:payload=z.read(member)
        atoms=read(io.StringIO(payload.decode()),format='vasp');filename=phase+'.extxyz'
        write(package/filename,atoms)
        phases.append(dict(phase=phase,file=filename,source_archive=archive.name,source_member=member,
            source_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),source_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),
            source_is_neutral=True,crystal_note='alpha_Li3N_SG191_not_paper_SG194' if phase=='Li3N' else None))
    shutil.copy2(ROOT/'sei.py',package/'sei.py')
    config=dict(phases=phases,files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in package.iterdir() if p.is_file()},
        engineering_strains=[0.005,0.01],strain_measure='Green_Lagrange_with_engineering_shear',stress_measure='second_Piola',
        fmax_eV_A=0.001,baseline_stress_limit_GPa=0.02,cell_steps=400,ionic_steps=200,
        range_sensitivity_limit=0.15,asymmetry_limit_GPa=0.5,
        method_source='de Jong 2015 related method, not established Nature direct citation',
        source_doi='10.1038/sdata.2015.9',production_MD_admitted=False,DFT_labels_created=0,
        author_checkpoint_version_known=False)
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    print('Prepared',len(phases),'neutral model-specific zero-pressure probes; no new DFT labels')

if __name__=='__main__':main()
