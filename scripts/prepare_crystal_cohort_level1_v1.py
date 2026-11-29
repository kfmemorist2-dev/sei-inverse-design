"""Freeze source-selected closed-shell LiCl/LiOH/monoclinic sulfate GPU inputs."""
from pathlib import Path
import hashlib,json,shutil,sqlite3
from pymatgen.io.vasp import Poscar
from build_sei_crystal_database import normalize

ROOT=Path(__file__).resolve().parents[1]


def main():
    report=ROOT/'results/crystal_cohort_PAW/job_195001/report.json'
    paw=json.loads(report.read_text());by_species={p['species']:p for p in paw['PAW_metadata']}
    out=ROOT/'deployment/crystal_cohort_level1_GPU_v1';out.mkdir(parents=True,exist_ok=False)
    selected=[('LiCl','9008665'),('LiOH','9008958'),('Li2SO4','1010467')]
    rows=[]
    connection=sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')
    for formula,ident in selected:
        material_id='COD:'+ident
        raw_path,digest=connection.execute('SELECT raw_path,raw_sha256 FROM single_phase WHERE id=?',(material_id,)).fetchone()
        source=ROOT/raw_path
        if hashlib.sha256(source.read_bytes()).hexdigest()!=digest:raise ValueError('Source CIF differs')
        qa,structure=normalize(source,formula)
        if structure is None or qa['source_conditions']['nonambient_text_requires_review']:raise ValueError('Selected source failed initial-phase review')
        case=formula+'_COD'+ident;folder=out/case;folder.mkdir()
        order=sorted({site.specie.symbol for site in structure},key=lambda s:(s!='Li',s))
        structure=structure.get_sorted_structure(key=lambda site:order.index(site.specie.symbol))
        mapping=[by_species['Li_sv' if s=='Li' else s] for s in order]
        nelect=sum(structure.composition[element]*metadata['ZVAL'] for element,metadata in zip(order,mapping))
        if nelect%2:raise ValueError('Odd-electron source not in closed-shell pilot branch')
        Poscar(structure,sort_structure=False).write_file(folder/'POSCAR');shutil.copy2(source,folder/'source.cif')
        rows.append(dict(case=case,material_id=material_id,formula=formula,source_CIF=raw_path,source_CIF_sha256=digest,
                         POSCAR=case+'/POSCAR',atoms=len(structure),NELECT=nelect,species_order=order,PAW_metadata=mapping,
                         source_QA=qa,method_branch='neutral_scalar_PBE_nonmagnetic_closed_shell_pilot',
                         measurement_conditions_unknown=True,ambient_phase_stability_not_claimed=True))
    connection.close()
    for name in ['run_crystal_cohort_level1_GPU_v1.py','run_bulk_pilot.py','normalize_VASP_text_inputs.py',
                 'queue_dedicated_DFT_parity.py','neb_raw_identity_contract.py','crystal_level1_contract.py']:
        shutil.copy2(ROOT/'scripts'/name,out/name)
    manifest=dict(materials=rows,PAW_archive=paw['source_archive'],PAW_metadata_report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),
                  required_GPU_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
                  cutoffs_eV=[650,750,850,950,1050,1150,1250,1350],
                  method_scope='Project PBE/PAW54 baseline; not original author input; dispersion/SOC/finite-T/full phase stability not admitted',
                  force_gate_eV_A=.005,residual_stress_gate_GPa=.05,energy_convergence_eV_atom=.001,stress_convergence_GPa=.05,
                  GPU_required=True,CPU_scientific_fallback=False,files={})
    manifest['files']={p.relative_to(out).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.rglob('*')) if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2))
    print('Frozen three source-selected Level1 cases:',[(r['case'],r['atoms'],r['NELECT']) for r in rows])


if __name__=='__main__':main()
