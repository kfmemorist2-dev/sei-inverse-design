"""Freeze new charged endpoints at the exact strict neutral elastic parent.

Does not launch jobs, overwrite prior models, or reuse old charged energies.
"""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Poscar
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    audit_file=registry['strict_bulk_GPU_native_audits']['Li2O'];audit_path=ROOT/audit_file;a=json.loads(audit_path.read_text())
    if not a['strict_parent_geometry_passed'] or not a['raw_native_tensor_audit_passed']:raise ValueError('Strict parent not admitted')
    archive=a['source_archive'];source=ROOT/'results/server_bundles'/archive['file']
    if sha(source.read_bytes())!=archive['sha256']:raise ValueError('Strict parent source differs')
    job=a['actual_scheduler_accounting'].split('|')[1]
    member=f"campaigns/bulk_seed_relax_continuation_v1/Li2O/job_{job}/{a['final_relaxation_stage']}/CONTCAR"
    with zipfile.ZipFile(source) as z:payload=z.read(member)
    if sha(payload)!=a['parent_CONTCAR_sha256']:raise ValueError('Strict parent CONTCAR differs')
    parent=Structure.from_str(payload.decode(),fmt='poscar');perfect=parent.copy();perfect.make_supercell([2,2,2])
    old=ROOT/'deployment/Li2O_2x2x2_charged_endpoints_v1';oldmanifest=json.loads((old/'manifest.json').read_text())
    for name,digest in oldmanifest['files'].items():
        if sha((old/name).read_bytes())!=digest:raise ValueError('Original geometric input differs')
    oldperfect=Structure.from_file(old/'perfect_reference_POSCAR')
    if [s.specie for s in perfect]!=[s.specie for s in oldperfect]:raise ValueError('Strict parent site ordering changed')
    differences=perfect.frac_coords-oldperfect.frac_coords;differences-=np.rint(differences)
    if np.linalg.norm(differences@perfect.lattice.matrix,axis=1).max()>1e-5:raise ValueError('Strict parent fractional sites need remapping')
    out=ROOT/'deployment/Li2O_strict_parent_endpoints_v1';out.mkdir(exist_ok=False);Poscar(perfect).write_file(out/'perfect_reference_POSCAR')
    rows=[];oldmeta=oldmanifest['metadata']
    for label,expected in [('initial',oldmeta['vacancy_site_in_perfect']),('final',oldmeta['final_vacancy_site_in_perfect'])]:
        original=Structure.from_file(old/label/'POSCAR');current=Structure(perfect.lattice,original.species,original.frac_coords)
        folder=out/label;folder.mkdir();Poscar(current).write_file(folder/'POSCAR')
        readback=Structure.from_file(folder/'POSCAR');identity=identify_vacancy(perfect,readback)
        if identity['vacancy_site_in_pristine']!=expected or identity['Li_assignment_max_A']>1e-5:raise ValueError('Strict input vacancy identity differs')
        incar=Incar.from_file(old/label/'INCAR');incar.update(EDIFF=1e-8,EDIFFG=-.003,NSW=240,NELM=220,IBRION=2,ISIF=2,POTIM=.2)
        if incar['NELECT']!=94 or incar['ENCUT']!=1150:raise ValueError('Unexpected charged method')
        incar.write_file(folder/'INCAR');(folder/'KPOINTS').write_bytes((old/label/'KPOINTS').read_bytes())
        rows.append(dict(endpoint=label,folder=label,NELECT=94,input_vacancy_audit=identity))
    metadata=dict(oldmeta,case=out.name,parent_archive=archive,parent_CONTCAR_sha256=sha(payload),
                  strict_neutral_parent_audit=audit_file,strict_neutral_parent_audit_sha256=sha(audit_path.read_bytes()),
                  strict_neutral_parent_force_eV_A=a['parent_force_eV_A'],strict_neutral_parent_stress_component_GPa=a['parent_stress_component_GPa'],
                  original_endpoint_geometry_manifest_sha256=sha((old/'manifest.json').read_bytes()),
                  original_parent_energies_or_barriers_reused=False,
                  limitation='New strict neutral-parent fixed cell; new charged endpoint relaxation required. No barrier, size convergence or conductivity assigned')
    initial=Structure.from_file(out/'initial/POSCAR');final=Structure.from_file(out/'final/POSCAR')
    displacement=final.cart_coords[oldmeta['moving_atom_after_removal']]-initial.cart_coords[oldmeta['moving_atom_after_removal']]
    metadata.update(hop_distance_A=float(np.linalg.norm(displacement)),moving_displacement_A=displacement.tolist(),
                    input_vacancy_audits=[dict(endpoint=row['endpoint'],**row['input_vacancy_audit']) for row in rows])
    prior=json.loads((ROOT/registry['Li2O_charged_NEB_raw_audit']).read_text())
    config=dict(metadata=metadata,records=rows,calculation_kind='endpoint_relaxation',force_acceptance_eV_A=.005,
                PAW_source_kind=oldmanifest['PAW_source_kind'],private_PAW_components=oldmanifest['private_PAW_components'],
                expected_PAW_sha256=prior['actual_PAW_sha256'],training_admitted=False,production_transport_admitted=False)
    for path in out.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    config['files']={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    (out/'executed_preparer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(package=out.name,manifest_sha256=sha((out/'manifest.json').read_bytes()),atoms=len(current),NELECT=94,parent_CONTCAR_sha256=sha(payload),inputs_readback_verified=True,submitted=False)))


if __name__=='__main__':main()
