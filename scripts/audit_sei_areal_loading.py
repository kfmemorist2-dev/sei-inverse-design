"""Use audited DFT cell volumes to check the first SEI target's areal inventory."""
import hashlib
import json
import sqlite3
import zipfile
from contextlib import closing

import numpy as np
from pymatgen.core import Composition, Structure
from scipy.constants import Avogadro
from scipy.optimize import linprog

from optimize_sei_composites import ROOT
from screen_sei_inverse_design import atoms


DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
SOURCE = ROOT / "results/sei_three_phase_transport_v6/summary.json"
OUT = ROOT / "results/sei_areal_loading_v10"
MODELS = {
    "LiF": ("COD:9008667", "DFT:LiF:original_native:b20db892444c8dcf", "LiF"),
    "beta_Li3N": ("project_polymorph:beta_Li3N_ideal", "DFT:L2:beta_Li3N_ideal:native:job194841", "Li3N"),
    "Li2O": ("COD:9009059", "DFT:Li2O:native:194891", "Li2O"),
}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def volume_evidence(db, phase, calculation, formula):
    row = db.execute("""SELECT g.id,g.raw_structure_sha256,g.structure_json,r.source_audit_path,
                               r.source_audit_sha256,r.provenance_json
                        FROM calculation_record r JOIN calculation_geometry g ON g.calculation_id=r.id
                        WHERE r.single_phase_id=? AND r.id=? AND g.role='undisplaced_relaxed_parent'""",
                     (phase, calculation)).fetchone()
    geometry, raw_sha, geometry_json, audit, audit_sha, provenance_json = row
    assert digest((ROOT/audit).read_bytes()) == audit_sha
    provenance = json.loads(provenance_json)
    source_archive = provenance["source_archive"]
    archive = ROOT/"results/server_bundles"/source_archive["file"]
    assert archive.stat().st_size == source_archive["bytes"] and digest(archive.read_bytes()) == source_archive["sha256"]
    with zipfile.ZipFile(archive) as raw:
        payload = raw.read(provenance["parent_member"])
    assert digest(payload) == raw_sha == provenance["parent_raw_sha256"]
    structure = Structure.from_str(payload.decode(),fmt="poscar")
    stored = Structure.from_dict(json.loads(geometry_json))
    assert structure.is_ordered and structure.composition == stored.composition
    assert np.allclose(structure.lattice.matrix,stored.lattice.matrix,atol=1e-8,rtol=0)
    assert np.allclose(structure.frac_coords,stored.frac_coords,atol=1e-8,rtol=0)
    reduced, factor = structure.composition.get_reduced_composition_and_factor()
    assert reduced == Composition(formula) and factor >= 1 and float(factor).is_integer()
    volume = structure.volume/factor*Avogadro*1e-24
    mass = float(reduced.weight)
    return dict(phase_id=phase,calculation_id=calculation,geometry_id=geometry,raw_geometry_sha256=raw_sha,
                source_audit=audit,source_audit_sha256=audit_sha,formula_units_per_DFT_cell=int(factor),
                volume_A3_per_DFT_cell=structure.volume,molar_volume_cm3_mol=volume,
                molar_mass_g_mol=mass,density_g_cm3=mass/volume)


def loading(volume_fraction, thickness_cm, evidence):
    amount = thickness_cm*volume_fraction/evidence["molar_volume_cm3_mol"]
    return dict(volume_fraction=volume_fraction,mol_cm2=amount,
                nmol_cm2=amount*1e9,microgram_cm2=amount*evidence["molar_mass_g_mol"]*1e6)


def nitrate_budget(phases, thickness_cm, beta_target, cap):
    # Variables are nmol/cm² of LiF, preformed beta, nitrate reaction extent,
    # and Li2O exported out of the counted inner layer.
    coefficient = {k: p["molar_volume_cm3_mol"]*1e-9/thickness_cm for k,p in phases.items()}
    lif = np.array([coefficient["LiF"],0,0,0])
    beta = np.array([0,coefficient["beta_Li3N"],coefficient["beta_Li3N"],0])
    oxide = np.array([0,0,3*coefficient["Li2O"],-coefficient["Li2O"]])
    nonnegative = [(0,None)]*4
    solution = {}

    def solve(cost, beta_constraint, bounds):
        a_eq = [lif+beta+oxide]
        b_eq = [1.]
        if beta_constraint:
            a_eq.append(beta)
            b_eq.append(beta_target)
        return linprog(cost,A_ub=[oxide,-oxide],b_ub=[cap,0.],
                       A_eq=a_eq,b_eq=b_eq,bounds=bounds,method="highs")

    closed = solve([0,0,0,0],True,[(0,None),(0,0),(0,None),(0,0)])
    assert closed.status == 2
    solution["all_beta_from_nitrate_with_all_oxide_retained_feasible"] = False
    mixed = solve([0,0,-1,0],True,nonnegative[:3]+[(0,0)])
    exported = solve([0,0,0,1],True,[(0,None),(0,0),(0,None),(0,None)])
    assert mixed.success and exported.success
    required_oxide = 3*beta_target*coefficient["Li2O"]/coefficient["beta_Li3N"]
    beta_ceiling = cap*coefficient["beta_Li3N"]/(3*coefficient["Li2O"])
    assert np.isclose(mixed.x[2]*coefficient["beta_Li3N"],beta_ceiling)
    assert np.isclose(exported.x[3]/(3*exported.x[2]),1-cap/required_oxide)
    solution.update(oxide_volume_fraction_if_all_beta_from_nitrate_and_retained=required_oxide,
                    max_nitrate_derived_beta_volume_fraction_at_oxide_cap=beta_ceiling,
                    max_nitrate_derived_share_of_beta_target_if_oxide_retained=beta_ceiling/beta_target,
                    min_fraction_of_produced_oxide_excluded_from_inner_layer=exported.x[3]/(3*exported.x[2]),
                    min_Li2O_excluded_nmol_cm2=exported.x[3],
                    mixed_case_retained_layer_volume_fractions=dict(LiF=float(lif@mixed.x),
                        beta_Li3N=float(beta@mixed.x),Li2O=float(oxide@mixed.x)))
    return solution


def main():
    raw = SOURCE.read_bytes()
    source = json.loads(raw)
    phi = source["results"]["two_axis_bridge_wide_contacts"]["inner_nitride_fraction"]
    thickness = source["inner_nm"]
    assert phi == .125 and thickness == 80
    thickness_cm = thickness * 1e-7
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        phases = {name:volume_evidence(db,*identity) for name,identity in MODELS.items()}
    reactants, products = {"LiNO3":1,"Li":8}, {"Li3N":1,"Li2O":3}
    assert atoms(reactants) == atoms(products)
    cap = .05
    report = dict(source_transport_sha256=digest(raw),crystal_db_sha256=digest(DB.read_bytes()),
                  inner_thickness_nm=thickness,ideal_crystal_volume_evidence=phases,
                  nominal_dense_inner_layer={k:loading(f,thickness_cm,phases[k])
                    for k,f in (("LiF",1-phi),("beta_Li3N",phi))},
                  provisional_Li2O_cap=loading(cap,thickness_cm,phases["Li2O"]),
                  formal_nitrate_conversion=dict(reactants=reactants,products=products,
                    beta_assignment="optimistic scenario; actual nitrate-derived nitride phase is unspecified"),
                  volume_feasibility=nitrate_budget(phases,thickness_cm,phi,cap),
                  scope="Dense, additive crystalline volumes from audited DFT parent structures. "
                        "Ideal full-occupancy beta is distinct from vacancy-rich beta. "
                        "The formal reaction provides a stoichiometric bound; oxide removal or transfer "
                        "is a hypothetical bookkeeping variable with no verified process.")
    OUT.mkdir(exist_ok=True)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:report[k] for k in ("nominal_dense_inner_layer","provisional_Li2O_cap","volume_feasibility")}))


if __name__=="__main__":
    main()
