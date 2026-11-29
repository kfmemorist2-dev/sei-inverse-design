"""Freeze the 3x3x3 Li2O endpoints for a matched charged-path size check."""
import hashlib
import json
import shutil
import zipfile
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar, Kpoints, Poscar

from audit_vacancy_endpoints import identify_vacancy

ROOT = Path(__file__).resolve().parents[1]
CASE = "Li2O_3x3x3_strict_endpoints_GPU_v1"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    previous = ROOT / "deployment/Li2O_strict_parent_endpoints_v1"
    prior = json.loads((previous / "manifest.json").read_bytes())
    source = prior["metadata"]
    audit_path = ROOT / source["strict_neutral_parent_audit"]
    if sha(audit_path.read_bytes()) != source["strict_neutral_parent_audit_sha256"]:
        raise ValueError("Strict neutral parent audit changed")
    audit = json.loads(audit_path.read_bytes())
    if not audit["strict_parent_geometry_passed"] or not audit["raw_native_tensor_audit_passed"]:
        raise ValueError("Strict source parent was not accepted")
    bundle = ROOT / "results/server_bundles" / audit["source_archive"]["file"]
    if sha(bundle.read_bytes()) != audit["source_archive"]["sha256"]:
        raise ValueError("Parent archive changed")
    job = audit["actual_scheduler_accounting"].split("|")[1]
    with zipfile.ZipFile(bundle) as archive:
        parent = archive.read(
            f"campaigns/bulk_seed_relax_continuation_v1/Li2O/job_{job}/{audit['final_relaxation_stage']}/CONTCAR"
        )
    if sha(parent) != audit["parent_CONTCAR_sha256"] or sha(parent) != source["parent_CONTCAR_sha256"]:
        raise ValueError("Neutral reference geometry changed")
    for name, digest in prior["files"].items():
        if sha((previous / name).read_bytes()) != digest:
            raise ValueError("Small-cell frozen endpoint package changed")
    old = Structure.from_file(previous / "initial/POSCAR")
    old_final = Structure.from_file(previous / "final/POSCAR")
    moving_small = source["moving_atom_after_removal"]
    direction = old_final.cart_coords[moving_small] - old.cart_coords[moving_small]
    if not np.allclose(direction, source["moving_displacement_A"], atol=1e-7, rtol=0):
        raise ValueError("Small-cell directed hop differs")
    perfect = Structure.from_str(parent.decode(), fmt="poscar")
    perfect.make_supercell([3, 3, 3])
    lithium = [i for i, site in enumerate(perfect) if site.specie.symbol == "Li"]
    vacancy = lithium[0]
    matches = []
    for i in lithium[1:]:
        _, image = perfect.lattice.get_distance_and_image(perfect[i].frac_coords, perfect[vacancy].frac_coords)
        displacement = (perfect[vacancy].frac_coords + image - perfect[i].frac_coords) @ perfect.lattice.matrix
        if np.allclose(displacement, direction, atol=1e-7, rtol=0):
            matches.append((i, image))
    if len(matches) != 1:
        raise ValueError("No unique identical directed hop in the larger cell")
    moving, image = matches[0]
    initial, final = perfect.copy(), perfect.copy()
    final.replace(moving, "Li", perfect[vacancy].frac_coords + image)
    initial.remove_sites([vacancy])
    final.remove_sites([vacancy])
    moving_output = moving - int(moving > vacancy)
    expected = {vacancy, moving}
    recovered = {identify_vacancy(perfect, s)["vacancy_site_in_pristine"] for s in (initial, final)}
    if expected != recovered or len(initial) != 80 or len(lithium) != 54:
        raise ValueError("Defect geometry does not match the intended size comparison")
    actual = final.cart_coords - initial.cart_coords
    if not np.allclose(actual[moving_output], direction, atol=1e-7, rtol=0) or np.count_nonzero(np.linalg.norm(actual, axis=1) > 1e-7) != 1:
        raise ValueError("Expected only the chosen Li atom to move")
    electron_count = 53 * 3 + 27 * 6 + 1
    output = ROOT / "deployment" / CASE
    output.mkdir()
    (output / "perfect_reference_POSCAR").write_bytes(Poscar(perfect).get_str().encode())
    (output / "strict_parent_CONTCAR").write_bytes(parent)
    (output / "parent_audit.json").write_bytes(audit_path.read_bytes())
    (output / "small_cell_manifest.json").write_bytes((previous / "manifest.json").read_bytes())
    records = []
    for index, (label, structure, missing) in enumerate((("initial", initial, vacancy), ("final", final, moving))):
        folder = output / label
        folder.mkdir()
        (folder / "POSCAR").write_bytes(Poscar(structure).get_str().encode())
        proof = identify_vacancy(perfect, Structure.from_file(folder / "POSCAR"))
        if proof["vacancy_site_in_pristine"] != missing or proof["Li_assignment_max_A"] > 1e-6:
            raise ValueError("Frozen POSCAR changed the defect identity")
        incar = Incar.from_file(previous / label / "INCAR")
        incar.update(NELECT=electron_count, NSW=8)
        (folder / "INCAR").write_bytes((str(incar) + "\n").encode())
        (folder / "KPOINTS").write_bytes(str(Kpoints.gamma_automatic([3, 3, 3])).encode())
        records.append(dict(index=index, case=label, material_id="Li2O:" + label, POSCAR=label + "/POSCAR",
                            vacancy_audit=proof))
    for name in ("run_bulk_pilot.py", "normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                 "neb_raw_identity_contract.py", "run_Li2O_3x3x3_strict_endpoints_GPU_v1.py"):
        source_dir = ROOT / ("deployment/crystal_cohort_level1_GPU_wave5_v1" if name == "run_bulk_pilot.py" else "scripts")
        shutil.copy2(source_dir / name, output / name)
    paw_path = ROOT / "results/crystal_catalog_PAW/job_195813/report.json"
    inventory = json.loads(paw_path.read_bytes())
    if inventory["Slurm_job"] != "195813":
        raise ValueError("Unexpected PAW inventory job")
    datasets = {p["species"]: p for p in inventory["PAW_metadata"]}
    config = dict(case=CASE, materials=records, atoms=80, NELECT=electron_count, charge_e=-1,
                  ENCUT_eV=1150, EDIFF_eV=1e-8, kmesh=[3, 3, 3], force_limit_eV_A=.005,
                  moving_displacement_A=direction.tolist(), moving_index_after_removal=moving_output,
                  imposed_vacancy_fraction=1/54, maximum_chunks=30, steps_per_chunk=8,
                  parent_CONTCAR_sha256=sha(parent), comparison_2x2x2_kmesh=source["kmesh"],
                  PAW_archive=inventory["source_archive"], PAW_metadata=[datasets["Li_sv"], datasets["O"]],
                  expected_PAW_sha256=prior["expected_PAW_sha256"],
                  required_GPU_binary_sha256="78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698",
                  files={p.relative_to(output).as_posix(): sha(p.read_bytes()) for p in sorted(output.rglob("*")) if p.is_file()})
    (output / "manifest.json").write_bytes((json.dumps(config, indent=2) + "\n").encode())
    print(json.dumps(dict(endpoints=len(records), atoms=len(initial), NELECT=electron_count, hop_A=direction.tolist(),
                          package_manifest_sha256=sha((output / "manifest.json").read_bytes()))))


if __name__ == "__main__":
    main()
