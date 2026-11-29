"""Freeze one genuine periodic multiphase DFT convergence/relaxation/elastic pilot."""
from pathlib import Path
import hashlib
import json
import shutil
import zipfile
from pymatgen.io.vasp import Incar, Kpoints, Poscar

ROOT = Path(__file__).resolve().parents[1]


def main():
    source = ROOT/'results/periodic_DFT_validation_V100_v1'
    row = next(r for r in json.loads((source/'result.json').read_text())['results']
               if r['endpoint'] == 'LiF_050pct_registry0')
    archive = source/(row['endpoint']+'_raw.zip')
    out = ROOT/'deployment/periodic_DFT_elastic_LiF050_reg0_v1'
    out.mkdir(exist_ok=False)
    with zipfile.ZipFile(archive) as z:
        xml = z.read('vasprun.xml')
        if hashlib.sha256(xml).hexdigest() != row['XML_sha256']:
            raise ValueError('Independent DFT source differs')
        poscar = z.read('POSCAR')
        for name, digest in row['source_record']['source_input_sha256'].items():
            if hashlib.sha256(z.read(name)).hexdigest() != digest:
                raise ValueError('Frozen periodic input differs')
        incar = Incar.from_str(z.read('INCAR').decode())
    structure = Poscar.from_str(poscar.decode()).structure
    if len(structure) != 50 or row['charge_e'] != 0 or row['NELECT'] != 232:
        raise ValueError('Wrong neutral 50-atom case')
    (out/'POSCAR').write_bytes(poscar.replace(b'\r\n', b'\n'))
    # Stronger starting point than the original frozen query; convergence is
    # still measured explicitly, never inferred from large absolute settings.
    incar.update(ENCUT=1250, EDIFF=1e-8, NELM=220, ISYM=0, ISPIN=1,
                 GGA='PE', IBRION=-1, NSW=0, NCORE=1, NPAR=1, KPAR=1)
    incar.write_file(out/'INCAR')
    (out/'INCAR').write_bytes((out/'INCAR').read_bytes().replace(b'\r\n', b'\n'))
    shutil.copy2(ROOT/'sei.py', out/'sei.py')
    config = dict(case=row['endpoint'], atoms=50, NELECT=232, charge_e=0,
        expected_paw_valence=[3,6,7], private_PAW_source='combined/Li_sv_S_F/POTCAR',
        source_XML_sha256=row['XML_sha256'],
        source_raw_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        static_settings=[dict(name='reference1250',ENCUT_eV=1250,kmesh=[8,6,2]),
                         dict(name='cut1450',ENCUT_eV=1450,kmesh=[8,6,2]),
                         dict(name='kfine1250',ENCUT_eV=1250,kmesh=[10,8,3])],
        thresholds=dict(energy_eV_atom=.001, stress_GPa=.05, force_difference_eV_A=.01,
                        relaxed_fmax_eV_A=.005, relaxed_stress_component_GPa=.05,
                        tensor_relative_displacement_difference=.05, tensor_asymmetry_GPa=.1),
        variable_cell_relaxation=dict(IBRION=2,ISIF=3,EDIFFG=-.005,NSW=200,POTIM=.2),
        native_workflow=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'),
        native_displacement_A=[.015,.0075],
        native_certificate_file='runtime/native_elastic_workflow_approved_v1.json',
        initial_geometry_status='frozen_model_minimum_with_measured_DFT_residual_force',
        relaxation_mobile_atoms='all; no slab vacuum or fixed layers',
        source_family='LiF_Li2S_coherent_periodic_laminate_holdout',
        selection_reason='Smallest already-labelled neutral multiphase periodic case; no best-ratio claim',
        training_admitted=False, production_MD_admitted=False,
        limitation='One coherent 50-atom laminate, not isotropic nanopolycrystal, fracture toughness or conductivity')
    config['files'] = {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    print('Frozen neutral 50-atom DFT elastic pilot with explicit cut/k and displacement gates')


if __name__ == '__main__':
    main()
