"""Freeze matched collinear Cu spin probes on ordered CIF structures."""
import hashlib
import json
import shutil
import sqlite3
from pathlib import Path

from pymatgen.io.cif import CifParser
from pymatgen.io.vasp import Poscar

from build_sei_crystal_database import normalize
from crystal_level1_contract import gamma_mesh

ROOT = Path(__file__).resolve().parents[1]
CASE = "cu_crystal_spin_probe_GPU_v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_probes(structure, material, formula):
    if formula == "CuF2":
        # The neutron CIF uses the short a axis. The other CIF has a short c
        # axis, so the analogous doubling there is only a trial pattern.
        axis = 0 if material == "COD:1533167" else 2
        structure.add_site_property("site_sign", [1, -1, 0, 0, 0, 0])
        scale = [1, 1, 1]
        scale[axis] = 2
        structure.make_supercell(scale)
        intercell = [1 if s.frac_coords[axis] % 1 < .5 - 1e-8 else -1 for s in structure]
        structure.add_site_property("cell_sign", intercell)
    else:
        scale = [1, 1, 1]
        signs = [(-1)**i for i in range(int(structure.composition["Cu"]))]
        structure.add_site_property("site_sign", [
            signs.pop(0) if s.specie.symbol == "Cu" else 0 for s in structure
        ])
        structure.add_site_property("cell_sign", [1] * len(structure))
    structure = structure.get_sorted_structure(key=lambda s: s.specie.symbol)
    sites = structure.site_properties["site_sign"]
    cells = structure.site_properties["cell_sign"]
    if sum(sites) != 0:
        raise ValueError("The in-cell alternating seed requires equal positive and negative Cu sites")
    probes = {
        "nonspin": None,
        "parallel": [float(abs(s)) for s in sites],
        "opposed_in_cell": list(map(float, sites)),
    }
    if formula == "CuF2":
        probes["opposed_translations"] = [float(abs(s) * c) for s, c in zip(sites, cells)]
        probes["opposed_both"] = [float(s * c) for s, c in zip(sites, cells)]
        if any(sum(probes[k]) != 0 for k in probes if k.startswith("opposed")):
            raise ValueError("Doubled magnetic supercell has an unbalanced seed")
    return structure, scale, probes


def main():
    report = ROOT / "results/crystal_catalog_PAW/job_195813/report.json"
    inventory = json.loads(report.read_bytes())
    prior = json.loads((ROOT / "deployment/crystal_cohort_level1_GPU_wave5_v1/manifest.json").read_bytes())
    if inventory["Slurm_job"] != "195813" or sha(report) != prior["PAW_metadata_report_sha256"]:
        raise ValueError("PAW inventory differs")
    paw = {r["species"]: r for r in inventory["PAW_metadata"]}
    with sqlite3.connect(ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite") as db:
        rows = db.execute("""
            SELECT id,formula,raw_path,raw_sha256,near_equivalent_to
            FROM single_phase WHERE status='ordered_level0_only'
                AND formula IN ('CuF2','CuS','Cu2S')
            ORDER BY CASE formula WHEN 'CuF2' THEN 0 ELSE 1 END,formula,id
        """).fetchall()
    package = ROOT / "deployment" / CASE
    package.mkdir()
    entries, deferred = [], []
    for material, formula, raw_path, digest, near in rows:
        source = ROOT / raw_path
        if sha(source) != digest:
            raise ValueError(f"Changed source {material}")
        qa, primitive = normalize(source, formula)
        if primitive is None:
            raise ValueError(f"Unordered source {material}")
        if len(primitive) > 64:
            deferred.append(dict(material_id=material, atoms=len(primitive), reason="GPU capacity pilot required"))
            continue
        structure = primitive
        if formula == "CuF2":
            structure, = CifParser(source, occupancy_tolerance=1).parse_structures(primitive=False)
            if len(structure) != 6 or not structure.is_ordered or any(
                (i < 2) != (s.specie.symbol == "Cu") for i, s in enumerate(structure)
            ):
                raise ValueError("Unexpected source site ordering for CuF2")
            structure.remove_oxidation_states()
        structure, scale, probes = make_probes(structure, material, formula)
        case = formula + "_" + material.replace(":", "_")
        folder = package / case
        folder.mkdir()
        shutil.copy2(source, folder / "source.cif")
        (folder / "POSCAR").write_bytes(Poscar(structure).get_str().encode())
        species = sorted(structure.composition.as_dict())
        datasets = [paw[s] for s in species]
        nelect = sum(structure.composition[s] * p["ZVAL"] for s, p in zip(species, datasets))
        if nelect % 2:
            raise ValueError("Matched nonspin branch requires even electron count")
        entries.append(dict(case=case, material_id=material, formula=formula, atoms=len(structure),
                            source_CIF=raw_path, source_CIF_sha256=digest, source_QA=qa,
                            near_equivalent_to=near, scale=scale, probes=probes, NELECT=nelect,
                            kmesh=gamma_mesh(structure.lattice.matrix, .20),
                            species_order=species, PAW_metadata=datasets))
    for name in ("run_bulk_pilot.py", "normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                 "neb_raw_identity_contract.py", "run_cu_crystal_spin_probe_GPU_v1.py"):
        source = ROOT / ("deployment/crystal_cohort_level1_GPU_wave5_v1" if name == "run_bulk_pilot.py" else "scripts") / name
        shutil.copy2(source, package / name)
    data = dict(materials=entries, deferred=deferred, ENCUT_eV=850, EDIFF_eV=1e-8,
                PAW_archive=inventory["source_archive"], PAW_metadata_report_sha256=sha(report),
                required_GPU_binary_sha256=prior["required_GPU_binary_sha256"],
                method_scope="Frozen geometry scalar-relativistic PBE. Collinear trial seeds, no U or SOC. No ground-state or converged ordering claim.",
                cu_f2_source="https://www.sciencedirect.com/science/article/pii/S0022369774801824",
                files={p.relative_to(package).as_posix(): sha(p) for p in sorted(package.rglob("*")) if p.is_file()})
    (package / "manifest.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(dict(cases=len(entries), calls=sum(len(e["probes"]) for e in entries),
                          deferred=deferred, sha256=sha(package / "manifest.json"))))


if __name__ == "__main__":
    main()
