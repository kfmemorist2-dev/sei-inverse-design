"""Freeze additional ordered neutral PBE structures from the audited catalog."""
import argparse
import hashlib
import json
import re
import shutil
import sqlite3
from pathlib import Path

from pymatgen.io.vasp import Poscar

ROOT = Path(__file__).resolve().parents[1]
PREVIOUS = ROOT / "deployment/crystal_cohort_level1_GPU_wave3_v1"
PAW_REPORT = ROOT / "results/crystal_catalog_PAW/job_195813/report.json"
FORMULAS = {
    4: {"Ag2O", "Ag2S", "AgF", "Al2O3", "AlF3", "AlN", "Li3P",
        "MgF2", "MgO", "MgS", "ZnF2", "ZnO", "ZnS"},
    5: {"Bi2O3", "Bi2S3", "BiF3", "SnF2", "SnO2", "SnS", "SnS2"},
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    from build_sei_crystal_database import normalize

    parser = argparse.ArgumentParser()
    parser.add_argument("--wave", type=int, choices=FORMULAS, default=4)
    wave = parser.parse_args().wave
    manifest = json.loads((PREVIOUS / "manifest.json").read_bytes())
    report = json.loads(PAW_REPORT.read_bytes())
    if sha(PAW_REPORT) != manifest["PAW_metadata_report_sha256"] or report["Slurm_job"] != "195813":
        raise ValueError("PAW inventory identity mismatch")
    by_species = {p["species"]: p for p in report["PAW_metadata"]}
    excluded = set()
    for path in (ROOT / "deployment").glob("crystal_cohort_level1_GPU*/manifest.json"):
        excluded.update(row["material_id"] for row in json.loads(path.read_bytes())["materials"])
    out = ROOT / "deployment" / f"crystal_cohort_level1_GPU_wave{wave}_v1"
    if out.exists():
        raise FileExistsError(out)
    pending = out.with_name(out.name + ".pending")

    materials, deferred = [], []
    with sqlite3.connect(ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite") as db:
        rows = db.execute("""
            SELECT p.id,p.formula,p.raw_path,p.raw_sha256,p.normalized_path,p.near_equivalent_to
            FROM single_phase p
            WHERE p.status='ordered_level0_only' AND NOT EXISTS
            (SELECT 1 FROM calculation_record c WHERE c.single_phase_id=p.id)
            ORDER BY CASE WHEN p.formula IN ('AgF','Ag2S') THEN 0 ELSE 1 END,p.formula,p.id
        """).fetchall()
    pending.mkdir()
    for material, formula, raw_path, digest, normalized_path, near in rows:
        if formula not in FORMULAS[wave] or material in excluded:
            continue
        source = ROOT / raw_path
        if sha(source) != digest:
            raise ValueError(f"Source CIF hash mismatch for {material}")
        qa, structure = normalize(source, formula)
        if structure is None:
            raise ValueError(f"Ordered catalog changed for {material}")
        order = sorted(structure.composition.element_composition.as_dict(), key=lambda s: (s != "Li", s))
        mapping = [by_species["Li_sv" if s == "Li" else s] for s in order]
        nelect = sum(structure.composition[s] * p["ZVAL"] for s, p in zip(order, mapping))
        if len(structure) > 64 or nelect % 2:
            deferred.append(dict(material_id=material, formula=formula, atoms=len(structure), NELECT=nelect,
                                 reason="outside_even_electron_64_atom_resource_branch"))
            continue
        if min(manifest["cutoffs_eV"]) < 1.3 * max(p["ENMAX_eV"] for p in mapping):
            raise ValueError(f"Cutoff below frozen PAW baseline for {material}")
        case = formula + "_" + re.sub(r"[^A-Za-z0-9_-]", "_", material)
        folder = pending / case
        folder.mkdir()
        ordered = structure.get_sorted_structure(key=lambda site: order.index(site.specie.symbol))
        (folder / "POSCAR").write_bytes(Poscar(ordered, sort_structure=False).get_str().encode())
        shutil.copy2(source, folder / "source.cif")
        qa["near_equivalent_to"] = near
        materials.append(dict(case=case, material_id=material, formula=formula, source_CIF=raw_path,
                              source_CIF_sha256=digest, catalog_normalized_sha256=sha(ROOT / normalized_path),
                              POSCAR=case + "/POSCAR", atoms=len(ordered), NELECT=nelect, species_order=order,
                              PAW_metadata=mapping, source_QA=qa,
                              method_branch="neutral_scalar_PBE_nonmagnetic_zero_pressure_relaxation",
                              ambient_phase_stability_not_claimed=True))
    for src in PREVIOUS.glob("*.py"):
        payload = src.read_bytes().replace(b"crystal_level1_GPU_wave3_v1", f"crystal_level1_GPU_wave{wave}_v1".encode())
        (pending / src.name).write_bytes(payload)
    manifest.update(materials=materials, deferred=deferred,
                    files={p.relative_to(pending).as_posix(): sha(p) for p in sorted(pending.rglob("*")) if p.is_file()})
    if wave == 5:
        manifest["method_scope"] = (
            "Scalar PBE/PAW54 structural baseline for Bi/Sn. "
            "SOC sensitivity must be resolved before electronic screening; no phase or insulation admission."
        )
    (pending / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    pending.rename(out)
    print(json.dumps(dict(cases=len(materials), deferred=deferred, sha256=sha(out / "manifest.json"))))


if __name__ == "__main__":
    main()
