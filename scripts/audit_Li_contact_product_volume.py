"""Reconstruct solid product inventories from the exact DFT reaction participants."""

import hashlib
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

from analyze_Li_contact import balance, formula_counts

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT = ROOT / "results/Li_contact_product_volume_v1.json"
NMOL_PER_CM3_MOL_NM = 100
MOLAR_CM3_PER_A3 = 0.602214076
OXIDE_CAP = .05
INNER_NM = 80
TRIAL_PARENT_FRACTION = .05


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get_geometry(db, calc, participant, evidence):
    identifier = participant["geometry_id"]
    raw_hash, geometry = db.execute(
        """SELECT raw_structure_sha256,structure_json FROM calculation_geometry
           WHERE id=? AND calculation_id=?""", (identifier, calc),
    ).fetchone()
    assert raw_hash == evidence["XML_sha256"]
    record = json.loads(geometry)
    units = evidence["formula_units_per_cell"]
    assert isinstance(units, int) and units > 0
    formula = participant["formula"]
    elements = Counter()
    for site in record["sites"]:
        species, = site["species"]
        assert species["occu"] == 1
        elements[species["element"]] += 1
    assert elements == {name: number*units for name, number in formula_counts(formula).items()}
    vol = abs(np.linalg.det(record["lattice"]["matrix"]))
    assert vol > 0 and np.isclose(vol, record["lattice"]["volume"], rtol=1e-10, atol=0)
    return dict(
        geometry_id=identifier, geometry_xml_sha256=raw_hash, formula_units_per_cell=units,
        A3_per_formula=vol/units, cm3_per_mol_formula=vol/units*MOLAR_CM3_PER_A3,
        energy_eV_per_formula=evidence["actual_energy_eV_formula"],
        strict_relaxation_evidence=evidence.get("strict_geometry_gate_passed"),
        **{key: participant[key] for key in ("side", "formula", "coefficient")},
    )


def complete_conversion(parent, products, li):
    vm = parent["cm3_per_mol_formula"] * parent["coefficient"]
    li_vm = li["cm3_per_mol_formula"] * li["coefficient"]
    volumes = {item["formula"]: item["coefficient"] * item["cm3_per_mol_formula"] for item in products}
    new_solid_volume = sum(volumes.values())
    assert new_solid_volume > 0
    trial = {}
    for formula, volume in volumes.items():
        thickness = INNER_NM * TRIAL_PARENT_FRACTION * volume / vm
        product = next(item for item in products if item["formula"] == formula)
        trial[formula] = dict(
            equivalent_dense_thickness_nm=thickness,
            fraction_of_fixed_target_inner_volume=thickness/INNER_NM,
            areal_loading_nmol_cm2=thickness * NMOL_PER_CM3_MOL_NM / product["cm3_per_mol_formula"],
        )
    oxide_ratio = volumes.get("Li2O", 0) / vm
    volume_change = new_solid_volume / vm - 1
    # For the free-thickness bookkeeping variant, unchanged material retains
    # 1-f of its initial volume and conversion replaces f with f*Vprod/Vparent.
    limit = OXIDE_CAP / (oxide_ratio - OXIDE_CAP * volume_change) if oxide_ratio else None
    return dict(
        retained_product_volume_over_parent_solid_volume=new_solid_volume / vm,
        retained_product_volume_over_parent_plus_consumed_metal_Li_volume=new_solid_volume / (vm + li_vm),
        consumed_metal_Li_volume_over_parent_solid_volume=li_vm / vm,
        product_volume_fractions_within_converted_solid={name: vol/new_solid_volume for name, vol in volumes.items()},
        product_inventory_for_5volpct_parent_fixed_80nm=trial,
        consumed_metal_Li_dense_equivalent_nm_for_5volpct_parent=INNER_NM*TRIAL_PARENT_FRACTION*li_vm/vm,
        maximum_initial_parent_fraction_for_oxide_cap_fixed_80nm=OXIDE_CAP/oxide_ratio if oxide_ratio else None,
        maximum_initial_parent_fraction_for_oxide_cap_free_thickness_bookkeeping=limit,
    )


def main():
    results = []
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        rows = db.execute(
            """SELECT c.id,c.source_audit_path,c.source_audit_sha256,c.model_scope_json,
                      c.provenance_json,p.value_json,p.unit,p.multiobjective_ranking_admitted
               FROM calculation_record c JOIN property_observation p ON p.calculation_id=c.id
               WHERE p.quantity='chosen_Li_reduction_energy' ORDER BY c.id"""
        )
        for calc, source, digest, read_scope, prov, delta, unit, admitted in rows:
            assert sha(ROOT / source) == digest and unit == "eV_per_balanced_reaction" and not admitted
            scope = json.loads(read_scope)
            participants = scope["participants"]
            evidence = json.loads(prov)["actual_participant_evidence"]
            grouped = {
                side: {row["formula"]: row["coefficient"] for row in participants if row["side"] == side}
                for side in ("reactants", "products")
            }
            assert all(grouped[side] == scope["balanced_" + side] for side in grouped)
            balance(dict(id=calc, **grouped))
            seen = [get_geometry(db, calc, row, evidence[row.get("reference_phase", row["formula"])]) for row in participants]
            products = [row for row in seen if row["side"] == "products"]
            initial = [row for row in seen if row["side"] == "reactants"]
            reconstructed = sum(row["energy_eV_per_formula"] * row["coefficient"] for row in products) - sum(
                row["energy_eV_per_formula"] * row["coefficient"] for row in initial
            )
            assert np.isclose(reconstructed, json.loads(delta), rtol=0, atol=1e-9)
            parent, = [row for row in initial if row["formula"] == scope["parent_source_family"]]
            li, = [row for row in initial if row["formula"] == "Li"]
            results.append(dict(
                calculation_id=calc, source_audit=source, source_audit_sha256=digest,
                reaction=grouped, selected_reaction_energy_eV=reconstructed, participants=seen,
                **complete_conversion(parent, products, li),
                real_conversion_fraction=None, product_topology=None, full_interface_stability_validated=False,
            ))
    assert len(results) >= 5
    report = dict(
        database_sha256=sha(DB), source_scope="Selected 0 K reaction witnesses from the exact participant cells. "
        "Product volumes are additive dense bulk reference volumes; no mechanical swelling, porosity, phase "
        "transformation stress, kinetics, metal percolation, or interfacial conductivity inferred.",
        fixed_inner_layer_nm=INNER_NM, trial_parent_fraction=TRIAL_PARENT_FRACTION,
        provisional_Li2O_volume_fraction_cap=OXIDE_CAP, complete_conversion_all_products_retained=True,
        reactions=results, fully_qualified_candidate=None,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in results:
        print(row["calculation_id"], row["retained_product_volume_over_parent_solid_volume"],
              row["product_volume_fractions_within_converted_solid"].get("Ag"),
              row["maximum_initial_parent_fraction_for_oxide_cap_fixed_80nm"])


if __name__ == "__main__":
    main()
