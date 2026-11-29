"""Freeze five continuation inputs for SG31 classes 1 through 4."""

import io
import json
import shutil
import zipfile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar, Poscar

from audit_phosphate_hop_coverage import OUT, ROOT, archived_parent, checked_bytes, sha
from audit_vacancy_endpoints import identify_vacancy

CASE = "SG31_phosphate_strict_endpoints_GPU_v1"
SPECIES = [("Li", 47), ("P", 16), ("O", 64)]


def endpoint(source):
    archive = source["raw_archive"]
    path = ROOT / "results/server_bundles" / archive["file"]
    prefix = source["source_directory"]
    with zipfile.ZipFile(io.BytesIO(checked_bytes(path, archive["sha256"]))) as raw:
        geometry = raw.read(f"{prefix}/CONTCAR")
        xml = raw.read(f"{prefix}/vasprun.xml")
        if sha(geometry) != source["CONTCAR_sha256"] or sha(xml) != source["XML_sha256"]:
            raise ValueError("Endpoint source differs from the raw audit")
        return geometry, raw.read(f"{prefix}/INCAR"), raw.read(f"{prefix}/KPOINTS")


def main():
    report_bytes = OUT.read_bytes()
    report = json.loads(report_bytes)
    sg31 = report["phases"]["SG31"]
    reference = archived_parent(sg31["parent_archive"], sg31["parent_member"], sg31["parent_CONTCAR_sha256"])
    reference.make_supercell([2, 2, 2])
    cases = {
        row["class_index"]: row for row in json.loads(
            (ROOT / "campaigns/remaining_transport_classes_v1/manifest.json").read_bytes()
        )["cases"] if row["phase"] == "Li3PO4"
    }
    sources = {row["class_index"]: row["endpoints"] for row in report["SG31_archived_screening_endpoints"]["classes"]}
    selected = [1, 2, 3, 4]
    if len({sources[i]["initial"]["CONTCAR_sha256"] for i in selected}) != 1:
        raise ValueError("These paths do not share an exact initial geometry")
    templates = {}
    seeds = {}
    for label, index, side in [
        ("common_initial", 1, "initial"), *[(f"class{i}_final", i, "final") for i in selected],
    ]:
        source = sources[index][side]
        geometry, inc, kpoints = endpoint(source)
        structure = Structure.from_str(geometry.decode(), fmt="poscar")
        sites = [atom.specie.symbol for atom in structure]
        proof = identify_vacancy(reference, structure)
        site_key = "vacancy_site_in_perfect" if side == "initial" else "final_vacancy_site_in_perfect"
        expected = cases[index][site_key]
        if sites != [symbol for symbol, count in SPECIES for _ in range(count)] or proof["vacancy_site_in_pristine"] != expected:
            raise ValueError(f"Archived geometry has a different vacancy or composition: {label}")
        incar = Incar.from_str(inc.decode())
        frozen = dict(ENCUT=1050, EDIFF=1e-7, NELECT=606, ISPIN=1, ISYM=0, ISIF=2, LWAVE=False, LCHARG=False)
        if any(incar[key] != value for key, value in frozen.items()):
            raise ValueError(f"Unexpected archived quantum settings: {label}")
        if kpoints.decode().splitlines()[2:4] != ["Gamma", "2 2 3"]:
            raise ValueError("Unexpected archived k-point mesh")
        incar.update(EDIFFG=-0.005, NSW=8, IBRION=2)
        templates[label] = (geometry, incar, kpoints, source, expected, proof)
        seeds[label] = read(io.StringIO(geometry.decode()), format="vasp")

    initial = seeds["common_initial"]
    paths = []
    for index in selected:
        case = cases[index]
        final = seeds[f"class{index}_final"]
        vacancy, moving = case["vacancy_site_in_perfect"], case["final_vacancy_site_in_perfect"]
        atom = moving - int(moving > vacancy)
        delta, distances = find_mic(final.positions - initial.positions, initial.cell, pbc=True)
        error = np.linalg.norm(delta[atom] + case["representative"]["displacement_A"])
        if error > 0.5 or np.argmax(distances) != atom:
            raise ValueError(f"Wrong periodic moving-atom branch: class {index}")
        paths.append(dict(class_index=index, initial="common_initial", final=f"class{index}_final",
                          class_representative=case["representative"], moving_atom_index=atom,
                          actual_Li_MIC_displacement_A=delta[atom].tolist(),
                          deviation_from_pristine_hop_A=float(error)))

    receipt = json.loads((ROOT / "results/phosphate_NEB_terminal_raw_evidence/job195884_archive195885/collection_receipt.json").read_bytes())
    with zipfile.ZipFile(io.BytesIO(checked_bytes(ROOT / receipt["local_file"], receipt["sha256"]))) as raw:
        name, = [name for name in raw.namelist() if name.endswith("/provenance.json")]
        precedent = json.loads(raw.read(name))
    paw = json.loads((ROOT / "results/crystal_catalog_PAW/job_195813/report.json").read_bytes())
    datasets = {row["species"]: row for row in paw["PAW_metadata"]}
    assembly = [datasets[name] for name in ("Li_sv", "P", "O")]
    originating = json.loads((ROOT / "deployment/phosphate_class0_NEB_GPU_v1/initial/paw_metadata.json").read_bytes())
    if [row["sha256"] for row in assembly] != [row["sha256"] for row in originating]:
        raise ValueError("PAW datasets differ from the accepted SG31 reference")

    output = ROOT / "deployment" / CASE
    output.mkdir()
    (output / "perfect_reference_POSCAR").write_bytes(Poscar(reference).get_str().encode())
    materials = []
    for index, (label, (geometry, incar, kpoints, source, vacancy, proof)) in enumerate(templates.items()):
        folder = output / label
        folder.mkdir()
        (folder / "POSCAR").write_bytes(geometry)
        (folder / "INCAR").write_bytes((str(incar) + "\n").encode())
        (folder / "KPOINTS").write_bytes(kpoints)
        materials.append(dict(index=index, case=label, material_id=f"SG31:{label}",
                              expected_vacancy_site=vacancy, vacancy_audit=proof, source=source))
    for source, target in (
        ("run_Li2O_3x3x3_strict_endpoints_GPU_v1.py", "run_endpoint.py"),
        ("archive_frozen_endpoint.py", "archive_endpoint.py"),
        *[(name, name) for name in ("normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                                   "neb_raw_identity_contract.py", "audit_vacancy_endpoints.py",
                                   "validate_interface_snapshot.py", "SG31_phosphate_strict_endpoints_GPU_v1.sbatch")],
    ):
        shutil.copyfile(ROOT / "scripts" / source, output / target)
    shutil.copyfile(ROOT / "deployment/crystal_cohort_level1_GPU_wave5_v1/run_bulk_pilot.py", output / "run_bulk_pilot.py")
    config = dict(
        case=CASE, phase_id="COD:9012500", species_counts=SPECIES, atoms=127, charge_e=-1, NELECT=606,
        ENCUT_eV=1050, EDIFF_eV=1e-7, kmesh=[2, 2, 3], force_limit_eV_A=0.005,
        steps_per_chunk=8, maximum_chunks=30, materials=materials, paired_NEB_candidates=paths,
        required_GPU_binary_sha256=precedent["GPU_backend"]["binary_sha256"],
        expected_PAW_sha256=precedent["PAW_sha256"], PAW_metadata=assembly, PAW_archive=paw["source_archive"],
        source_hop_audit=OUT.relative_to(ROOT).as_posix(), source_hop_audit_sha256=sha(report_bytes),
        strict_endpoints_verified=False, NEB_barriers_eV=None, ionic_conductivity_S_cm=None,
        files={path.relative_to(output).as_posix(): sha(path.read_bytes()) for path in sorted(output.rglob("*")) if path.is_file()},
    )
    (output / "manifest.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(dict(case=CASE, unique_endpoints=len(materials), candidate_pairs=len(paths),
                          manifest_sha256=sha((output / "manifest.json").read_bytes()))))


if __name__ == "__main__":
    main()
