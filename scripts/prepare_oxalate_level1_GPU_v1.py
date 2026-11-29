"""Freeze the motif-screened public-MP oxalate for baseline GPU Level 1."""
from pathlib import Path
from contextlib import closing
import argparse
import hashlib
import json
import shutil
import sqlite3
from pymatgen.io.vasp import Poscar
from build_sei_crystal_database import normalize
from crystal_anion_contract import screen_oxalate_motif

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--paw-report',type=Path,required=True)
    args=parser.parse_args();report=args.paw_report.resolve()
    report.relative_to(ROOT)
    paw=json.loads(report.read_text());by_species={p['species']:p for p in paw['PAW_metadata']}
    material='MaterialsProject_OPTIMADE:mp-1190287'
    with closing(sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')) as c:
        raw_path,digest,status=c.execute('SELECT raw_path,raw_sha256,status FROM single_phase WHERE id=?',(material,)).fetchone()
    assert status=='ordered_level0_only'
    source=ROOT/raw_path
    if sha(source)!=digest:raise ValueError('Source CIF changed')
    qa,structure=normalize(source,'Li2C2O4')
    if structure is None:raise ValueError('Source normalization failed')
    motif=screen_oxalate_motif(structure)
    if not motif['applicable'] or not motif['geometric_motif_passed']:raise ValueError('Oxalate identity failed')
    order=['Li','C','O'];structure=structure.get_sorted_structure(key=lambda site:order.index(site.specie.symbol))
    mapping=[by_species['Li_sv' if s=='Li' else s] for s in order]
    nelect=sum(structure.composition[element]*metadata['ZVAL'] for element,metadata in zip(order,mapping))
    if len(structure)!=16 or nelect!=76:raise ValueError('Unexpected actual source composition')
    out=ROOT/'deployment/oxalate_level1_GPU_v1';out.mkdir(parents=True,exist_ok=False)
    case='Li2C2O4_MP1190287';folder=out/case;folder.mkdir()
    Poscar(structure,sort_structure=False).write_file(folder/'POSCAR');shutil.copy2(source,folder/'source.cif')
    row=dict(case=case,material_id=material,formula='Li2C2O4',source_CIF=raw_path,source_CIF_sha256=digest,
             POSCAR=case+'/POSCAR',atoms=len(structure),NELECT=nelect,species_order=order,PAW_metadata=mapping,
             source_QA=qa,anion_motif_screen=motif,method_branch='neutral_scalar_PBE_nonmagnetic_closed_shell_pilot',
             upstream_calculated_structure_not_experimental=True,upstream_deprecation_status_unknown=True,
             measurement_conditions_unknown=True,ambient_phase_stability_not_claimed=True,
             dispersion_sensitivity_not_verified=True)
    for name in ['run_crystal_cohort_level1_GPU_v1.py','run_bulk_pilot.py','normalize_VASP_text_inputs.py',
                 'queue_dedicated_DFT_parity.py','neb_raw_identity_contract.py','crystal_level1_contract.py']:
        shutil.copy2(ROOT/'scripts'/name,out/name)
    acquisition=ROOT/'results/crystal_database_v1/materials_project_OPTIMADE_acquisition_manifest.json'
    manifest=dict(materials=[row],PAW_archive=paw['source_archive'],PAW_metadata_report_sha256=sha(report),
                  PAW_metadata_report=report.relative_to(ROOT).as_posix(),public_MP_acquisition_manifest_sha256=sha(acquisition),
                  required_GPU_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
                  cutoffs_eV=[650,750,850,950,1050,1150,1250,1350],
                  method_scope='Project scalar PBE/PAW54 baseline. Upstream geometry only; no transferred energies. Dispersion/SOC/finite-T/full phase stability not admitted',
                  force_gate_eV_A=.005,residual_stress_gate_GPa=.05,energy_convergence_eV_atom=.001,stress_convergence_GPa=.05,
                  GPU_required=True,CPU_scientific_fallback=False)
    manifest['files']={p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*')) if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(json.dumps(dict(package=out.relative_to(ROOT).as_posix(),manifest_sha256=sha(out/'manifest.json'),atoms=len(structure),NELECT=nelect)))

if __name__=='__main__':main()
