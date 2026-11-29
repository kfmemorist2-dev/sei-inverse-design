"""Evaluate selected audited reaction energies with a variable Li reservoir."""

import hashlib
import json
import math
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

from analyze_Li_contact import balance


ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT = ROOT / "results/Li_contact_voltage_witnesses_v1.json"
TRIAL_V = (0., .25, .5, .75, 1., 1.5, 2., 3., 4.)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate():
    rows = []
    common_lithium = set()
    common_li_paw = set()
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        records = db.execute(
            """SELECT c.id, c.single_phase_id, c.source_audit_path, c.source_audit_sha256,
                      c.model_scope_json, c.provenance_json, o.value_json, o.unit,
                      o.numerical_controls_json, o.multiobjective_ranking_admitted
               FROM calculation_record c JOIN property_observation o ON c.id=o.calculation_id
               WHERE o.quantity='chosen_Li_reduction_energy' ORDER BY c.id"""
        )
        for calc, phase, source, file_hash, scope_text, prov_text, val, unit, ctrls, admitted in records:
            if sha(ROOT / source) != file_hash or unit != "eV_per_balanced_reaction" or admitted:
                raise ValueError(f"Unexpected reaction provenance or scope: {calc}")
            scope = json.loads(scope_text)
            participants = json.loads(prov_text)["actual_participant_evidence"]
            witness = json.loads(ctrls)["raw_reaction_witness"]
            reactants = scope["balanced_reactants"]
            products = scope["balanced_products"]
            if reactants != witness["reactants"] or products != witness["products"]:
                raise ValueError(f"Conflicting stoichiometry: {calc}")
            balance(dict(id=calc, reactants=reactants, products=products))
            if "Li" in products or reactants.get("Li", 0) <= 0:
                raise ValueError(f"Reduction requires net metallic Li consumption: {calc}")
            n_li = reactants["Li"]
            mapping = witness["energy_phase_mapping"]
            lithium = participants[mapping["Li"]]
            common_lithium.add((lithium["XML_sha256"], lithium["actual_energy_eV_formula"]))
            common_li_paw.add(witness["actual_common_PAW_hashes"]["Li_sv"])
            net = Counter(products)
            net.subtract(reactants)
            recomputed = math.fsum(coef * participants[mapping[name]]["actual_energy_eV_formula"]
                                   for name, coef in net.items())
            energy = float(json.loads(val))
            target = float(witness["summed_numerical_convergence_target_eV"])
            if (not math.isclose(recomputed, energy, abs_tol=1e-9, rel_tol=0)
                    or not math.isclose(energy, witness["delta_E_eV_reaction"], abs_tol=1e-9, rel_tol=0)
                    or not math.isfinite(target) or target <= 0 or energy >= -target):
                raise ValueError(f"Raw energies do not support the reported downhill witness: {calc}")
            phase_label = scope["parent_source_family"]
            rows.append({
                "calculation_id": calc,
                "catalog_lineage_id": phase,
                "parent_formula": phase_label,
                "exact_parent_XML_sha256": participants[mapping[phase_label]]["XML_sha256"],
                "route": {"reactants": reactants, "products": products},
                "source_audit": source,
                "source_audit_sha256": file_hash,
                "li_consumed_per_balanced_reaction": n_li,
                "eV_per_reaction_at_metallic_Li": energy,
                "eV_per_metallic_Li_at_zero_V": energy / n_li,
                "chosen_reaction_zero_crossing_V_vs_Li": -energy / n_li,
                "numerical_screen_halfwidth_V": target / n_li,
                "grid": [{
                    "V_vs_Li": voltage,
                    "eV_per_balanced_reaction": energy + n_li * voltage,
                    "chosen_reaction_downhill_beyond_numerical_target": energy + n_li * voltage < -target,
                } for voltage in TRIAL_V],
            })
    (li_xml, li_ref), = common_lithium
    (li_paw_hash,) = common_li_paw
    if len(rows) < 5:
        raise ValueError("An existing contact witness is missing")
    rows.sort(key=lambda row: row["chosen_reaction_zero_crossing_V_vs_Li"], reverse=True)
    channels = {str(voltage): [
        row for row in rows if next(record["chosen_reaction_downhill_beyond_numerical_target"]
                                    for record in row["grid"] if record["V_vs_Li"] == voltage)
    ] for voltage in TRIAL_V}
    return {
        "database_sha256": sha(DB),
        "metallic_Li_reference": {"XML_sha256": li_xml, "eV_per_Li": li_ref, "PAW_sha256": li_paw_hash},
        "reservoir_model": "mu_Li(U) = E0_Li_metal - U in eV/Li; delta_E(U) = delta_E(0) + n_Li U.",
        "scope": "Selected bulk crystalline references at 0 K. Zero crossings are route-specific, "
                 "with no electrochemical onset, passivation, kinetic or complete-phase-hull claim. "
                 "Numerical target is a screen, not a rigorous error bound. Lineage IDs do not license transfer to other parent geometries.",
        "downhill_parent_formulas_by_voltage": {voltage: sorted({row["parent_formula"] for row in chosen})
                                                for voltage, chosen in channels.items()},
        "downhill_phase_ids_by_voltage": {voltage: sorted({row["catalog_lineage_id"] for row in chosen})
                                          for voltage, chosen in channels.items()},
        "witnesses": rows,
        "multiobjective_ranking_admitted": False,
    }


if __name__ == "__main__":
    report = evaluate()
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in report["witnesses"]:
        print(row["parent_formula"], row["chosen_reaction_zero_crossing_V_vs_Li"])
