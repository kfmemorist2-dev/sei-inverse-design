"""Immutable held-out neutral periodic DFT labels from closed GPU calls."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import write
from pymatgen.io.vasp import Poscar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from curate_bulk_and_interface_v2 import labels


def main():
    p=argparse.ArgumentParser();p.add_argument('--version',default='v1');args=p.parse_args()
    if not args.version.replace('_','').isalnum():raise ValueError('Unsafe version')
    source=ROOT/'results/periodic_DFT_validation_V100_v1'
    rows=json.loads((source/'partial_result.json').read_text())['results']
    out=ROOT/'datasets'/('periodic_independent_validation_'+args.version);out.mkdir(exist_ok=False)
    all_frames=[];reports=[]
    for row in rows:
        case=row['endpoint'];archive=source/(case+'_raw.zip')
        if not archive.exists():continue
        with zipfile.ZipFile(archive) as z:
            payload=z.read('vasprun.xml');poscar=z.read('POSCAR')
            if hashlib.sha256(payload).hexdigest()!=row['XML_sha256']:raise ValueError('XML fingerprint differs')
            for name,digest in row['source_record']['source_input_sha256'].items():
                if hashlib.sha256(z.read(name)).hexdigest()!=digest:raise ValueError('Exact query input changed')
        xml=ET.fromstring(payload)
        if float(xml.find("parameters//i[@name='NELECT']").text)!=row['source_record']['NELECT']:raise ValueError('Actual electron count differs')
        symbols=[str(s.specie) for s in Poscar.from_str(poscar.decode()).structure]
        family='LiF_Li2S_coherent_periodic_laminate_holdout'
        frames,report=labels(payload,symbols,family,dict(case=case,
            geometry_status='frozen_model_geometry_not_DFT_relaxed_minimum',
            source_GPU_job='periodic_neutral_DFT_V100_v1_20261105',
            source_raw_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
            split_group='independent_periodic_validation_only',training_admitted=False),
            mobile=np.ones(len(symbols),bool))
        if len(frames)!=1:raise ValueError('Expected exactly one complete static neutral label')
        all_frames.extend(frames);reports.append(dict(case=case,**report))
    if not all_frames:raise ValueError('No fully verified periodic neutral labels available')
    write(out/'frames.extxyz',all_frames)
    manifest=dict(data_file='frames.extxyz',data_sha256=hashlib.sha256((out/'frames.extxyz').read_bytes()).hexdigest(),
        frames=len(all_frames),cases=reports,independent_chemical_families=1,
        chemical_system='Li_F_S',same_bulk_parents_and_laminate_family=True,
        random_same_family_frame_split_allowed=False,fixed_atoms=0,
        actual_charge_e=0,training_admitted=False,production_MD_admitted=False,
        independent_relaxed_DFT_minimum=False,independent_elastic_tensor=False,
        source_provenance_sha256=hashlib.sha256((source/'provenance.json').read_bytes()).hexdigest())
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2));print('Verified and froze',len(all_frames),'independent periodic DFT static labels; training admission false')


if __name__=='__main__':main()
