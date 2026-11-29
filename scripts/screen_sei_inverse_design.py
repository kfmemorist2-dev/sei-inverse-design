"""Screen existing SEI designs against targets and link synthesis evidence without new DFT."""
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path, PureWindowsPath

import numpy as np
from pymatgen.core import Composition

from optimize_sei_composites import ROOT, young, pareto

RESULTS = ROOT / "results"
CONFIG = ROOT / "config/sei_inverse_targets_v1.json"
CANDIDATES = RESULTS / "composite_design_v1/candidates.sqlite"
STRUCTURES = RESULTS / "composite_design_3d_v1/structures.sqlite"
PHASE_DB = RESULTS / "crystal_database_v1/sei_crystal_phases.sqlite"


def read_db(path):
    return sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)


def hs_young(k, g, fraction):
    """Isotropic Hashin–Shtrikman bounds using extrema of phase moduli."""
    def bounds(k0, g0):
        zeta = g0*(9*k0+8*g0)/(6*(k0+2*g0))
        bulk = 1/float(fraction @ (1/(k+4*g0/3)))-4*g0/3
        shear = 1/float(fraction @ (1/(g+zeta)))-zeta
        return young(bulk, shear)
    return [bounds(min(k), min(g)), bounds(max(k), max(g))]


def atoms(side):
    totals = Counter()
    for formula, coefficient in side.items():
        for element, amount in Composition(formula).get_el_amt_dict().items():
            totals[element] += coefficient*amount
    return dict(totals)


def reaction_evidence():
    query = """
    SELECT s.id, s.formula, r.id, r.model_scope_json, o.value_json, o.unit,
           r.source_audit_path, r.source_audit_sha256
    FROM property_observation o JOIN calculation_record r ON r.id=o.calculation_id
    JOIN single_phase s ON s.id=r.single_phase_id
    WHERE o.quantity='chosen_Li_reduction_energy'
    """
    with read_db(PHASE_DB) as db:
        for phase, formula, calc, payload, value, unit, source, digest in db.execute(query):
            scope = json.loads(payload)
            rea, prod = [scope["balanced_"+side] for side in ("reactants","products")]
            if atoms(rea) != atoms(prod) or unit != "eV_per_balanced_reaction":
                raise ValueError(f"Invalid balanced reaction evidence: {calc}")
            yield dict(phase=phase, formula=formula, calculation=calc,
                       reactants=rea, products=prod, reaction_energy_eV=json.loads(value),
                       source=source, source_sha256=digest, scope="selected 0 K reference reaction")


def mechanical_separation_evidence():
    """Read frozen cleavage and adhesion witnesses with their source crystal IDs."""
    query = """
    SELECT c.id,c.single_phase_id,c.interface_id,o.quantity,o.unit,o.value_json,
           o.numerical_controls_json,c.model_scope_json,c.source_audit_path,c.source_audit_sha256
    FROM calculation_record c JOIN property_observation o ON o.calculation_id=c.id
    WHERE o.quantity IN ('rigid_work_of_separation_J_m2','rigid_interface_work_of_separation_J_m2')
    """
    witnesses = {}
    with read_db(PHASE_DB) as db:
        rows = db.execute(query).fetchall()
    for calc, phase, interface, quantity, unit, value, controls, scope, source, digest in rows:
        if unit != "J/m^2":
            raise ValueError("Unexpected work-of-separation unit")
        meta = json.loads(scope)
        if calc not in witnesses:
            raw = (ROOT/source).read_bytes()
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError("Work-of-separation raw audit differs")
            entry = dict(id=calc, quantity=quantity, unit=unit, source_audit=source,
                         source_audit_sha256=digest, scope=meta)
            if phase:
                entry.update(phase_ids=[phase], hkl=meta["hkl"], energy_curve=[])
            else:
                if interface != "DFT_geometry:LiF_Li2S:101_101:job194832":
                    raise ValueError("New interface witness requires explicit crystallographic lineage")
                candidate = ROOT/"results/atomistic_interfaces/LiF_Li2S_101_101"
                manifest = json.loads((candidate/"manifest.json").read_bytes())
                settings = manifest["settings"]
                sources = {PureWindowsPath(path).name:h for path,h in manifest["inputs"].items()}
                seed_ids = []
                for side in ("substrate", "film"):
                    filename = PureWindowsPath(settings[side]).name
                    cif = ROOT/"inputs/cod"/filename
                    if hashlib.sha256(cif.read_bytes()).hexdigest() != sources[filename]:
                        raise ValueError("Matched-interface crystal source changed")
                    seed_ids.append("COD:"+cif.stem)
                actual = json.loads(raw)["records"]["combined"]["metadata"]
                case = ROOT/"campaigns/interface_pilot_v1/LiF_Li2S_101_101"
                source_meta = json.loads((case/"metadata.json").read_bytes())
                if (PureWindowsPath(source_meta["source"]).name != "candidate-0001.cif"
                    or hashlib.sha256((case/"POSCAR").read_bytes()).hexdigest() != actual["original_input_sha256"]):
                    raise ValueError("Actual interface reference cannot be bound to its source")
                entry.update(phase_ids=seed_ids, hkl=[settings["substrate_hkl"],settings["film_hkl"]],
                             interface_id=interface, termination=manifest["candidates"][0]["termination"])
            witnesses[calc] = entry
        if phase:
            witnesses[calc]["energy_curve"].append(dict(gap_A=json.loads(controls)["gap_A"],
                                                        work_J_m2=json.loads(value)))
        else:
            witnesses[calc]["work_J_m2"] = json.loads(value)
    for witness in witnesses.values():
        if "energy_curve" in witness:
            witness["energy_curve"].sort(key=lambda p:p["gap_A"])
    return list(witnesses.values())


def evaluate(row, phases, witnesses, target, max_asr):
    route_scope = "laminate" if row["topology"] == "laminate" else "mixture"
    ids = row["phases"]
    materials = [phases[p]["formula"] for p in ids]
    layer = route_scope == "laminate"
    inner = ids[:1] if layer else ids
    contact_witnesses = [
        dict(reaction, exact_catalog_id=reaction["phase"] in inner)
        for reaction in witnesses
        if reaction["formula"] in [phases[p]["formula"] for p in inner]
        and reaction["reaction_energy_eV"] < 0
    ]
    mechanics = None
    bounds = None
    if layer:
        mechanics = (row["inner_E_GPa"] >= target["inner_min_GPa"] and
                     row["outer_E_GPa"] <= target["outer_max_GPa"] and
                     all(phases[a]["E_GPa"] > phases[b]["E_GPa"] for a,b in zip(ids,ids[1:])))
    else:
        k,g = [np.array([phases[p][key] for p in ids]) for key in ("B_GPa","G_GPa")]
        bounds = hs_young(k,g,np.array(row["volume_fractions"]))
        if not row["E_reuss_GPa"]-1e-7 <= bounds[0] <= bounds[1]+1e-7 <= row["E_voigt_GPa"]+2e-7:
            raise ValueError("Hashin–Shtrikman result violates Voigt–Reuss envelope")
    transport = row.get("sigma_li_S_cm") or {}
    modeled_asr = transport.get("film_ASR_with_internal_contacts_ohm_cm2")
    routes = [dict(id=r["id"], evidence="phase intersection only",
                   shared_phases=sorted(set(materials) & set(r["phases"])))
              for r in target["routes"] if set(materials) & set(r["phases"])]
    return dict(id=row["id"], topology=row["topology"], phase_ids=ids, formulas=materials,
                thickness_nm=row["total_thickness_nm"], layer_thickness_nm=row.get("layer_thickness_nm"),
                fractions=row["volume_fractions"],
                E_parallel_GPa=row.get("E_parallel_GPa"), E_perpendicular_GPa=row.get("E_perpendicular_GPa"),
                inner_E_GPa=row.get("inner_E_GPa"), outer_E_GPa=row.get("outer_E_GPa"),
                max_adjacent_modulus_ratio=row.get("max_adjacent_modulus_ratio"),
                isotropic_HS_E_GPa=bounds, mechanical_target_pass=mechanics,
                li_contact_selected_reactions=contact_witnesses, literature_partial_matches=routes,
                bulk_sigma_min_S_cm=row["total_thickness_nm"]*1e-7/max_asr,
                modeled_ASR_internal_contacts_only_ohm_cm2=modeled_asr,
                modeled_ASR_internal_contacts_pass=None if modeled_asr is None else modeled_asr<=max_asr,
                full_cell_interface_ASR_pass=None, electronic_leakage_pass=None, fracture_pass=None,
                exact_synthesis_verified=False, qualified=False)


def main():
    target = json.loads(CONFIG.read_bytes())
    max_asr = target["sei_polarization_budget_mV"]/target["current_density_mA_cm2"]
    with read_db(CANDIDATES) as db:
        phases = {i:json.loads(p) for i,p in db.execute("SELECT * FROM phase")}
        candidates = [json.loads(p) for p, in db.execute("SELECT prediction_json FROM design")]
        settings = json.loads(db.execute("SELECT value_json FROM metadata WHERE key='settings'").fetchone()[0])
    if settings["temperature_K"] != target["temperature_K"]:
        raise ValueError("Recompute candidates at the target temperature")
    with read_db(STRUCTURES) as db:
        structures = [json.loads(p) for p, in db.execute("SELECT result_json FROM morphology")]
    witnesses = list(reaction_evidence())
    rows = [evaluate(r,phases,witnesses,target,max_asr) for r in candidates]
    separation = mechanical_separation_evidence()
    cleavage = {r["phase_ids"][0]:r["id"] for r in separation if "energy_curve" in r}
    interfaces = {tuple(sorted(r["phase_ids"])):r["id"] for r in separation if "interface_id" in r}
    for row in rows:
        phases_in_row = row["phase_ids"]
        pairs = [tuple(sorted(p)) for p in zip(phases_in_row,phases_in_row[1:])] if row["topology"]=="laminate" else []
        row["mechanical_witnesses"] = dict(
            frozen_cleavage_same_catalog_phase=[cleavage[p] for p in phases_in_row if p in cleavage],
            frozen_separation_same_adjacent_phase_pair=[interfaces[p] for p in pairs if p in interfaces],
            adjacent_pairs_without_rigid_interface_reference=sorted({p for p in pairs if p not in interfaces}),
            orientation_and_moisture_matched=False)
    mech = [r for r in rows if r["mechanical_target_pass"]]
    # These are candidates for additional checks, not candidates with demonstrated compatibility.
    shortlist = [r for r in mech if not r["li_contact_selected_reactions"]]
    gap_counts = Counter(tuple(p) for r in shortlist for p in r["mechanical_witnesses"]["adjacent_pairs_without_rigid_interface_reference"])
    front = pareto(shortlist,lambda r:(-r["inner_E_GPa"], r["outer_E_GPa"], r["max_adjacent_modulus_ratio"]))
    examples = {}
    for row in sorted(front,key=lambda r:(r["max_adjacent_modulus_ratio"],
                                           sum((v-1/len(r["fractions"]))**2 for v in r["fractions"]))):
        examples.setdefault(tuple(row["phase_ids"]),row)
    out = RESULTS/"sei_inverse_design_v1"
    out.mkdir(exist_ok=True)
    with sqlite3.connect(out/"inverse_candidates.sqlite") as db:
        db.execute("CREATE TABLE IF NOT EXISTS candidate(id TEXT PRIMARY KEY, evidence_json TEXT NOT NULL)")
        db.execute("CREATE TABLE IF NOT EXISTS route(id TEXT PRIMARY KEY, evidence_json TEXT NOT NULL)")
        db.execute("DELETE FROM candidate")
        db.execute("DELETE FROM route")
        for table, records in (("candidate", rows), ("route", target["routes"])):
            db.executemany(f"INSERT INTO {table} VALUES (?,?)",[(r["id"],json.dumps(r)) for r in records])
    report = dict(candidate_count=len(rows), mechanical_pass_count=len(mech),
                  mechanical_pass_with_Li_reaction_flag=sum(bool(r["li_contact_selected_reactions"]) for r in mech),
                  shortlist_without_known_reaction_flag_count=len(shortlist),
                  mechanical_front_without_known_reaction_flag_count=len(front),
                  qualified_count=0, qualified_missing=["wet fracture/adhesion", "measured contact ASR",
                      "electron leakage", "Li-contact persistence", "verified synthesis of exact architecture"],
                  target=target, budget_ASR_ohm_cm2=max_asr, reaction_evidence=witnesses,
                  separation_evidence=separation,
                  shortlisted_with_frozen_adjacent_pair_witness_count=sum(bool(
                      r["mechanical_witnesses"]["frozen_separation_same_adjacent_phase_pair"]) for r in shortlist),
                  shortlist_rigid_interface_reference_gaps=[dict(phase_ids=p,
                      formulas=[phases[x]["formula"] for x in p],candidate_count=count) for p,count in gap_counts.most_common()],
                  representative_candidates=list(examples.values()), three_dimensional_candidates=structures,
                  sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in (CANDIDATES, STRUCTURES, PHASE_DB, CONFIG)})
    (out/"summary.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps({key:value for key,value in report.items() if key.endswith("count")}))
    for r in list(examples.values())[:5]:
        print(r["formulas"],r["layer_thickness_nm"],r["max_adjacent_modulus_ratio"])


if __name__ == "__main__":
    main()
