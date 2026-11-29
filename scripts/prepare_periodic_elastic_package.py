from pathlib import Path
import hashlib
import json
import shutil
from ase.io import read,write

ROOT=Path(__file__).resolve().parents[1]

def main():
    old=ROOT/'deployment/periodic_fraction_probe_v1'
    manifest=json.loads((old/'manifest.json').read_text())
    if hashlib.sha256((old/'geometries.extxyz').read_bytes()).hexdigest()!=manifest['file_sha256']:raise ValueError('Frozen periodic geometries changed')
    frames=read(old/'geometries.extxyz',index=':')
    out=ROOT/'deployment/periodic_binary_elastic_v1';out.mkdir(exist_ok=False)
    records=[]
    for frame in frames:
        case=frame.info['case'];filename=case+'.extxyz';write(out/filename,frame)
        records.append(dict(phase=case,file=filename,source_sha256=frame.info['source_sha256'],
            target_fraction=frame.info['target_fraction'],actual_fraction=frame.info['actual_fraction'],
            chemical_phases=['LiF','Li2S'],periodic_unlike_interfaces=2,source_is_neutral=True,
            label_scope='Prospective MLIP static mechanical prediction, not DFT or production MD'))
    shutil.copy2(ROOT/'sei.py',out/'sei.py')
    config=dict(phases=records,files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()},
        engineering_strains=[.005,.01],strain_measure='Green_Lagrange_with_engineering_shear',stress_measure='second_Piola',
        fmax_eV_A=.001,baseline_stress_limit_GPa=.02,cell_steps=400,ionic_steps=200,
        range_sensitivity_limit=.15,asymmetry_limit_GPa=.5,directional_elasticity=True,
        model_only_static_pilot=True,DFT_labels_created=0,production_MD_admitted=False,
        source_doi='10.1038/sdata.2015.9',method_source='Related strain-stress method applied to a periodic laminate; not original author structure',
        source_geometry_manifest=manifest)
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    print('Prepared',len(records),'binary model-static elastic probes, directional moduli retained')

if __name__=='__main__':main()
