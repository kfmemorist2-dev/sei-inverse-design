"""Enumerate SEI architectures using existing observations, without quantum calculations."""
import argparse
import hashlib
import itertools
import json
import math
import sqlite3
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
MODEL = "sei-composite-v1"


def load_phases(db):
    rows = db.execute("""
        SELECT s.id, s.formula, r.id, r.source_audit_path, r.source_audit_sha256,
               o.quantity, o.value_json, o.unit
        FROM calculation_record r JOIN single_phase s ON s.id=r.single_phase_id
        JOIN property_observation o ON o.calculation_id=r.id
        WHERE r.calculation_type IN ('native_elastic_halfstep','relaxed_ion_finite_strain_elastic')
          AND o.quantity IN ('B_GPa','G_GPa','E_GPa')
        ORDER BY s.id,r.id,o.quantity
    """)
    phases = {}
    for phase, formula, calc, source, digest, quantity, value, unit in rows:
        if formula in ("Li", "Ag"):  # Elemental metal references.
            continue
        record = phases.setdefault(phase, dict(formula=formula, calculation=calc,
                                               source=source, source_sha256=digest))
        if record["calculation"] != calc:
            raise ValueError(f"Select one explicit elastic record per phase: {phase}")
        if unit != "GPa":
            raise ValueError(f"Unexpected elastic unit: {unit}")
        record[quantity] = json.loads(value)
    for p in phases.values():
        k, g, e = (p[key] for key in ("B_GPa", "G_GPa", "E_GPa"))
        if min(k, g, e) <= 0 or not math.isclose(e, young(k, g), rel_tol=1e-6):
            raise ValueError(f"Inconsistent elastic data: {p['calculation']}")
    return phases


def young(k, g):
    return 9*k*g/(3*k+g)


def stiffness(k, g):
    c = np.zeros((6, 6))
    c[:3, :3] = k-2*g/3
    c[np.diag_indices(3)] += 2*g
    c[3:, 3:] = np.eye(3)*g
    return c


def laminate(tensors, fractions):
    """Continuous in-plane strain and normal traction, engineering Voigt notation."""
    p, q = [0, 1, 5], [2, 3, 4]
    a, b, d = (np.zeros((3, 3)) for _ in range(3))
    for c, f in zip(tensors, fractions):
        pq = c[np.ix_(p, q)]
        inverse = np.linalg.inv(c[np.ix_(q, q)])
        a += f*(c[np.ix_(p, p)]-pq@inverse@pq.T)
        b += f*pq@inverse
        d += f*inverse
    normal = np.linalg.inv(d)
    result = np.zeros((6, 6))
    result[np.ix_(p, p)] = a+b@normal@b.T
    result[np.ix_(p, q)] = b@normal
    result[np.ix_(q, p)] = normal@b.T
    result[np.ix_(q, q)] = normal
    return result


def mixed_moduli(k, g, f):
    voigt = [float(f@k), float(f@g)]
    reuss = [1/float(f@(1/k)), 1/float(f@(1/g))]
    return voigt, reuss


def mori_tanaka(k, g, f, matrix):
    km, gm = k[matrix], g[matrix]
    z = gm*(9*km+8*gm)/(6*(km+2*gm))
    def effective(values, base, shift):
        concentration = (base+shift)/(values+shift)
        return float((f*concentration)@values / (f@concentration))
    return effective(k, km, 4*gm/3), effective(g, gm, z)


def bruggeman(sigma, f):
    low, high = float(min(sigma)), float(max(sigma))
    if low == high:
        return low
    return math.exp(brentq(lambda x: float(f@((sigma-math.exp(x))/(sigma+2*math.exp(x)))),
                           math.log(low), math.log(high)))


def available(records, names, key, temperature):
    matches = [records.get(name, {}).get(key) for name in names]
    if any(row is None or row["temperature_K"] != temperature for row in matches):
        return None
    if any(not row.get("source") or not row.get("conditions") or
           not math.isfinite(row["value"]) or row["value"] <= 0 for row in matches):
        raise ValueError(f"Invalid sourced input for {key}: {names}")
    return np.array([row["value"] for row in matches])


def transport(names, f, layer, inputs, thickness_nm, temperature, key):
    sigma = available(inputs.get("materials", {}), names, key, temperature)
    if sigma is None:
        return None
    thickness_cm = thickness_nm*1e-7
    if layer:
        values = dict(sigma_in_plane_S_cm=float(f@sigma),
                      sigma_through_plane_bulk_S_cm=1/float(f@(1/sigma)),
                      per_layer_bulk_ASR_ohm_cm2=(thickness_cm*f/sigma).tolist())
        values["bulk_ASR_ohm_cm2"] = sum(values["per_layer_bulk_ASR_ohm_cm2"])
        if key == "sigma_li_S_cm":
            pairs = [inputs.get("internal_interfaces", {}).get(a+"|"+b)
                     for a, b in zip(names, names[1:])]
            if all(r is not None and r["temperature_K"] == temperature for r in pairs):
                if any(not r.get("source") or not r.get("conditions") or
                       not math.isfinite(r["ASR_ohm_cm2"]) or r["ASR_ohm_cm2"] < 0 for r in pairs):
                    raise ValueError("Invalid internal interface ASR")
                values["film_ASR_with_internal_contacts_ohm_cm2"] = (
                    values["bulk_ASR_ohm_cm2"] + sum(r["ASR_ohm_cm2"] for r in pairs))
        return values
    return dict(sigma_series_bound_S_cm=1/float(f@(1/sigma)),
                sigma_parallel_bound_S_cm=float(f@sigma),
                sigma_bruggeman_S_cm=bruggeman(sigma, f))


def partitions(total, count, minimum):
    if count == 1:
        if total >= minimum:
            yield (total,)
        return
    for part in range(minimum, total-(count-1)*minimum+1):
        for tail in partitions(total-part, count-1, minimum):
            yield (part, *tail)


def evaluate(names, ticks, topology, phases, tensors, args, inputs):
    f = np.array(ticks)/sum(ticks)
    records = [phases[name] for name in names]
    k = np.array([p["B_GPa"] for p in records])
    g = np.array([p["G_GPa"] for p in records])
    e = np.array([p["E_GPa"] for p in records])
    layer = topology == "laminate"
    result = dict(topology=topology, phases=list(names), volume_fractions=f.tolist(),
                  total_thickness_nm=args.thickness_nm,
                  fracture_toughness=None, interfacial_adhesion=None)
    if layer:
        c = laminate([tensors[name] for name in names], f)
        s = np.linalg.inv(c)
        # Positive log jumps correspond to increasing stiffness away from the Li surface.
        jumps = np.diff(np.log(e))
        result.update(layer_thickness_nm=(args.thickness_nm*f).tolist(),
                      E_parallel_GPa=1/s[0, 0], E_perpendicular_GPa=1/s[2, 2],
                      G_parallel_GPa=c[5, 5], G_perpendicular_GPa=c[3, 3],
                      inner_E_GPa=e[0], outer_E_GPa=e[-1],
                      max_adjacent_modulus_ratio=float(np.exp(np.abs(jumps).max())),
                      mechanical_target_pass=bool(e[0] >= args.inner_min and e[-1] <= args.outer_max
                                                  and np.all(jumps < 0)))
    else:
        v, r = mixed_moduli(k, g, f)
        result.update(E_voigt_GPa=young(*v), E_reuss_GPa=young(*r),
                      mori_tanaka_E_GPa={name: young(*mori_tanaka(k, g, f, i))
                                         for i, name in enumerate(names) if f[i] >= .5})
    for key in ("sigma_li_S_cm", "sigma_e_S_cm"):
        result[key] = transport(names, f, layer, inputs, args.thickness_nm, args.temperature_K, key)
    token = json.dumps([MODEL, topology, names, ticks, args.thickness_nm], separators=(",", ":"))
    result["id"] = hashlib.sha256(token.encode()).hexdigest()[:20]
    return result


def pareto(rows, objectives):
    if not rows:
        return []
    scores = np.round(np.array([objectives(row) for row in rows]), 9)
    unique, assignment = np.unique(scores, axis=0, return_inverse=True)
    efficient = np.array([not np.any(np.all(unique <= point, axis=1) &
                                      np.any(unique < point, axis=1)) for point in unique])
    return [row for row, keep in zip(rows, efficient[assignment]) if keep]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--database", type=Path, default=ROOT/"results/crystal_database_v1/sei_crystal_phases.sqlite")
    p.add_argument("--inputs", type=Path, default=ROOT/"config/composite_design_inputs_v1.json")
    p.add_argument("--output", type=Path, default=ROOT/"results/composite_design_v1")
    p.add_argument("--steps", type=int, default=10)
    p.add_argument("--thickness-nm", type=float, default=100)
    p.add_argument("--temperature-K", type=float, default=298.15)
    p.add_argument("--inner-min", type=float, default=100)
    p.add_argument("--outer-max", type=float, default=55)
    args = p.parse_args()
    if args.steps < 3 or not all(math.isfinite(v) and v > 0 for v in (
            args.thickness_nm, args.temperature_K, args.inner_min, args.outer_max)):
        p.error("Require at least three steps and positive physical parameters")
    inputs = json.loads(args.inputs.read_bytes())
    with sqlite3.connect(args.database.resolve().as_uri()+"?mode=ro", uri=True) as db:
        phases = load_phases(db)
    for name, record in inputs.get("additional_phases", {}).items():
        if name in phases:
            raise ValueError(f"Duplicate phase ID: {name}")
        if not all(record.get(key) for key in ("formula", "source", "conditions")):
            raise ValueError(f"Provide provenance and test conditions for {name}")
        if record["temperature_K"] != args.temperature_K:
            continue
        e, nu = record["E_GPa"], record["poisson"]
        if not math.isfinite(e) or e <= 0 or not -1 < nu < .5:
            raise ValueError(f"Invalid measured modulus or Poisson ratio: {name}")
        phases[name] = dict(record, B_GPa=e/(3*(1-2*nu)), G_GPa=e/(2*(1+nu)))
    tensors = {name: stiffness(r["B_GPa"], r["G_GPa"]) for name, r in phases.items()}
    rows = []
    for size in (2, 3):
        grid = list(partitions(args.steps, size, 1))
        for topology, combinations in (
                ("laminate", itertools.permutations(phases, size)),
                ("isotropic_mixture", itertools.combinations(phases, size))):
            for names in combinations:
                rows.extend(evaluate(names, ticks, topology, phases, tensors, args, inputs) for ticks in grid)
    eligible = [r for r in rows if r.get("mechanical_target_pass")]
    def mechanical(r):
        return -r["inner_E_GPa"], r["outer_E_GPa"], r["max_adjacent_modulus_ratio"]
    mechanical_front = pareto(eligible, mechanical)
    coupled = [r for r in eligible if r["sigma_li_S_cm"] and r["sigma_e_S_cm"]
               and "film_ASR_with_internal_contacts_ohm_cm2" in r["sigma_li_S_cm"]]
    coupled_front = pareto(coupled, lambda r: (*mechanical(r),
        r["sigma_li_S_cm"]["film_ASR_with_internal_contacts_ohm_cm2"],
        r["sigma_e_S_cm"]["sigma_through_plane_bulk_S_cm"]))
    args.output.mkdir(parents=True, exist_ok=True)
    db_path = args.output/"candidates.sqlite"
    with sqlite3.connect(db_path) as db:
        db.executescript("""
            CREATE TABLE IF NOT EXISTS phase(id TEXT PRIMARY KEY, evidence_json TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS design(id TEXT PRIMARY KEY, topology TEXT NOT NULL,
                mechanical_pass INTEGER, mechanical_pareto INTEGER NOT NULL,
                transport_pareto INTEGER NOT NULL, prediction_json TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY, value_json TEXT NOT NULL);
        """)
        db.execute("DELETE FROM phase")
        db.execute("DELETE FROM design")
        db.execute("DELETE FROM metadata")
        db.executemany("INSERT INTO phase VALUES (?,?)", [(k,json.dumps(v)) for k,v in phases.items()])
        mf, cf = ({r["id"] for r in front} for front in (mechanical_front, coupled_front))
        db.executemany("INSERT INTO design VALUES (?,?,?,?,?,?)", [
            (r["id"], r["topology"], r.get("mechanical_target_pass"), r["id"] in mf, r["id"] in cf,
             json.dumps(r, allow_nan=False)) for r in rows])
        db.executemany("INSERT INTO metadata VALUES (?,?)", [(k,json.dumps(v)) for k,v in dict(
            model=MODEL, input_evidence=inputs, source_db_sha256=hashlib.sha256(args.database.read_bytes()).hexdigest(),
            settings=dict(steps=args.steps, temperature_K=args.temperature_K, thickness_nm=args.thickness_nm,
                          inner_min_GPa=args.inner_min, outer_max_GPa=args.outer_max)).items()])
    examples = []
    for r in sorted(mechanical_front, key=lambda r: (r["max_adjacent_modulus_ratio"],
                                                     -r["inner_E_GPa"], r["outer_E_GPa"],
                                                     sum((x-1/len(r["phases"]))**2 for x in r["volume_fractions"]))):
        if r["phases"] not in [x["phases"] for x in examples]:
            examples.append(r)
    summary = dict(model=MODEL, phases=phases, candidates=len(rows), mechanical_target_pass=len(eligible),
                   mechanical_pareto=len(mechanical_front), coupled_pareto=len(coupled_front),
                   transport_covered=sum(r["sigma_li_S_cm"] is not None for r in rows),
                   mechanical_examples=examples, coupled_candidates=coupled_front,
                   fracture_ranking_status="requires phase fracture and interface cohesive data")
    (args.output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps({key:summary[key] for key in ("candidates","mechanical_target_pass","mechanical_pareto",
                                                  "coupled_pareto","transport_covered")}))


if __name__ == "__main__":
    main()
