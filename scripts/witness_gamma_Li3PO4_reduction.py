"""Bind a selected Li reduction reaction to the exact elastic gamma parent."""

import hashlib
import io
import json
import math
import sqlite3
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from contextlib import closing, nullcontext
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.io import read

from Li_contact_witness_contract import METHOD, reaction_witness
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result


ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "deployment/gamma_phosphate_finite_strain_GPU_v1"
AUDIT = ROOT / "results/gamma_all24_closed_points_full_raw_audit_v1.json"
DONOR = ROOT / "results/Li_contact_transferred_raw_audit_v4_for_database/analysis.json"
REPORT = ROOT / "results/Li_contact_witnesses_v4/job_194897/report.json"
DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT = ROOT / "results/gamma_Li3PO4_Li_reduction_witness_v1.json"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def read_gamma(connection=None):
    config = json.loads((CASE / "manifest.json").read_bytes())
    audit = json.loads(AUDIT.read_bytes())
    reference = audit["parent_raw_audit"]
    archive = config["baseline_archive"]
    source = ROOT / "results/server_bundles" / archive["file"]
    if source.stat().st_size != archive["bytes"] or sha(source.read_bytes()) != archive["sha256"]:
        raise ValueError("Gamma raw archive identity differs")
    prefix = "campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/relax2/"
    with ZipFile(source) as raw:
        xml, structure, outcar, stdout, gpu = [
            raw.read(prefix + name) for name in ("vasprun.xml", "CONTCAR", "OUTCAR", "vasp.stdout", "GPU_backend.json")
        ]
    if (sha(xml) != reference["XML_sha256"] or sha(structure) != reference["CONTCAR_sha256"]
            or sha(structure) != config["baseline_CONTCAR_sha256"] or structure != (CASE / "parent_POSCAR").read_bytes()):
        raise ValueError("Gamma archived raw geometry/XML differs from the elastic reference")
    database = closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) if connection is None else nullcontext(connection)
    with database as db:
        geometry_id, parent_hash = db.execute(
            """SELECT g.id,g.raw_structure_sha256 FROM calculation_geometry g
               JOIN calculation_record c ON c.id=g.calculation_id WHERE c.single_phase_id='COD:9011924'
               AND c.calculation_type='relaxed_ion_finite_strain_elastic' AND g.role='undisplaced_relaxed_parent'"""
        ).fetchone()
    if parent_hash != sha(structure):
        raise ValueError("Gamma archive does not bind to the deployed elastic observation")
    require_normal_gpu_termination(outcar, stdout)
    gpu_fields = json.loads(gpu)
    if gpu_fields["CPU_fallback_allowed"] or gpu_fields["binary_sha256"] != config["required_binary_sha256"]:
        raise ValueError("Parent GPU backend differs")
    parsed = ET.fromstring(xml)
    tags = ("GGA", "ISPIN", "LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR", "ENMAX")
    settings = {key: parsed.find(f"parameters//i[@name='{key}']").text.strip() for key in tags}
    if any(settings[key] != required for key, required in zip(tags[:6], ("PE", "1", "F", "F", "F", "F"))):
        raise ValueError("Gamma Hamiltonian incompatible with the Li contact references")
    mesh = list(map(int, parsed.find("kpoints/generation/v[@name='divisions']").text.split()))
    if mesh != config["kmesh"] or float(settings["ENMAX"]) != config["ENCUT_eV"]:
        raise ValueError("Gamma actual k mesh or cutoff differs")
    paw = config["expected_PAW_metadata"]
    if [row["pseudopotential"] for row in paw_signature(xml)] != [row["titel"] for row in paw]:
        raise ValueError("Actual gamma PAW slots differ")
    atoms = read(io.BytesIO(xml), format="vasp-xml")
    final = read(io.StringIO(structure.decode()), format="vasp")
    units = len(atoms) // 8
    positions = atoms.get_scaled_positions(wrap=False) - final.get_scaled_positions(wrap=False)
    if (units != 4 or Counter(atoms.get_chemical_symbols()) != {"Li": 3 * units, "P": units, "O": 4 * units}
            or atoms.get_chemical_symbols() != final.get_chemical_symbols()
            or not np.allclose(atoms.cell.array, final.cell.array, atol=1e-7, rtol=0)
            or np.max(np.abs(positions - np.rint(positions))) > 1e-7):
        raise ValueError("Actual gamma XML geometry or formula differs")
    with tempfile.TemporaryDirectory() as temp:
        p = Path(temp)
        (p / "vasprun.xml").write_bytes(xml)
        quantum = charge_and_result(p)
    force = float(np.linalg.norm(quantum["forces_eV_A"], axis=1).max())
    stress = float(np.max(np.abs(quantum["stress_VASP_kbar"])) * .1)
    if (quantum["charge_e"] != 0 or quantum["NELECT"] != config["NELECT"]
            or not math.isfinite(quantum["energy_eV"]) or force > .005 or stress > .05
            or abs(force - reference["force_eV_A"]) > 1e-9
            or abs(stress - reference["stress_component_GPa"]) > 1e-9):
        raise ValueError("Gamma parent is not a strict neutral energy reference")
    return dict(
        chemical_formula="Li3PO4", method=METHOD, energy_eV_formula=quantum["energy_eV"] / units,
        formula_units_per_cell=units, paw_sha256={row["species"]: row["sha256"] for row in paw},
        strict_geometry_gate_passed=True, energy_reference_accepted=True,
        # Numerical screening target used by the shared witness contract.
        numerical_target_eV_atom=.001, final_geometry_cutoff_k_convergence_independently_verified=False,
        raw_archive=archive, raw_archive_prefix=prefix, source_XML_sha256=sha(xml),
        final_CONTCAR_sha256=sha(structure), elastic_parent_geometry_id=geometry_id,
        actual_force_eV_A=force, actual_stress_component_GPa=stress, kmesh=mesh,
        ENCUT_eV=config["ENCUT_eV"], catalog_phase_id="COD:9011924",
    )


def evaluate(connection=None):
    original = json.loads(REPORT.read_bytes())
    checks = json.loads(DONOR.read_bytes())
    if not checks["transferred_raw_audit_passed"] or checks["source_report_sha256"] != sha(REPORT.read_bytes()):
        raise ValueError("Common Li reduction reference audit differs")
    references = {}
    for name in ("Li", "Li2O", "Li3P", "Li3PO4"):
        row = original["energies"][name]
        raw, = [item for item in checks["energy_records"] if item["phase"] == name]
        if (raw["source_XML_sha256"] != row["source_XML_sha256"]
                or abs(raw["energy_eV_formula"] - row["energy_eV_formula"]) > 1e-8
                or raw["force_eV_A"] > .005 or raw["stress_GPa"] > .05):
            raise ValueError("Common reactant/product energy is not raw verified")
        references[name] = row
    definition = dict(id="gamma_Li3PO4_Li_reduction_to_phosphide",
                      reactants={"Li3PO4": 1, "Li": 8}, products={"Li3P": 1, "Li2O": 4},
                      must_use_strict_geometry=True)
    previous = reaction_witness(definition, references)
    alternate = references["Li3PO4"]
    references["Li3PO4"] = read_gamma(connection)
    result = reaction_witness(definition, references)
    energy = result["delta_E_eV_reaction"]
    delta = energy - previous["delta_E_eV_reaction"]
    if not math.isclose(delta, alternate["energy_eV_formula"] - references["Li3PO4"]["energy_eV_formula"],
                        abs_tol=1e-10, rel_tol=0):
        raise ValueError("Only the Li3PO4 parent energy should change")
    return dict(
        **result, energy_references=references,
        counterfactual_SG31_parent_XML_sha256=alternate["source_XML_sha256"],
        SG31_same_products_delta_E_eV_reaction=previous["delta_E_eV_reaction"],
        gamma_minus_SG31_delta_E_eV_reaction=delta,
        route_zero_crossing_V_vs_Li=-energy / 8,
        difference_resolves_polymorph_ranking=False,
        source_references={p.relative_to(ROOT).as_posix(): sha(p.read_bytes())
                           for p in (AUDIT, DONOR, REPORT, CASE / "manifest.json")},
    )


if __name__ == "__main__":
    result = evaluate()
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({key: result[key] for key in ("delta_E_eV_reaction",
          "gamma_minus_SG31_delta_E_eV_reaction", "route_zero_crossing_V_vs_Li")}))
