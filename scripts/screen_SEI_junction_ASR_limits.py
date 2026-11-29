"""Invert the modeled 10-ohm-cm² budget for individual ionic junctions."""

import json

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import cg

from screen_partial_SEI_channel_blockage import OUT as BANK, sha
from screen_SEI_outer_thickness import evaluate

OUT = BANK / "junction_ASR_limits_32.json"
JUNCTIONS = ("Li_inner", "inner_outer", "outer_electrolyte")


def solve_voltage(matrix, rhs):
    """Diagonally precondition the symmetric positive-definite voxel network."""
    preconditioner = diags(1 / matrix.diagonal()).tocsr()
    voltage, status = cg(matrix, rhs, M=preconditioner, rtol=1e-13, maxiter=12000)
    residual = np.linalg.norm(matrix @ voltage - rhs) / np.linalg.norm(rhs)
    if status or residual > 1e-8:
        raise RuntimeError(f"Voxel network failed iterative convergence: {status}, residual {residual:.3g}")
    return voltage


def film_asr(inner, sigmas, conditions, outer, contacts):
    return evaluate(inner, conditions["outer_nm"], sigmas, outer, contacts,
                    conditions["inner_nm"], linear_solver=solve_voltage)


def limit(inner, sigmas, conditions, outer, ideal, junction):
    budget = conditions["film_budget_ohm_cm2"]
    if ideal > budget:
        return None

    def asr(local):
        contacts = [0., 0., 0.]
        contacts[junction] = local
        return film_asr(inner, sigmas, conditions, outer, contacts)

    high = asr(budget)
    if high < budget:
        raise ValueError("A full-plane contact resistance must itself bound the total ASR")
    ceiling = brentq(lambda value: asr(value) - budget, 0, budget, xtol=1e-7)
    if abs(asr(ceiling) - budget) > 2e-6:
        raise ValueError("The contact limit did not reclose the film budget")
    return ceiling


def main():
    blockage = BANK / "comparison.json"
    refinement = BANK / "mechanical_transport_refinement.json"
    base = json.loads(blockage.read_bytes())
    refined = json.loads(refinement.read_bytes())
    bank = BANK / base["voxel_and_flux_archive"]
    if sha(bank) != base["archive_sha256"] or sha(bank) != refined["geometry_archive_sha256"]:
        raise ValueError("Unexpected geometry bank")
    with np.load(bank, allow_pickle=False) as archive:
        inner = archive["phase_index_zyx"][0].repeat(4, 0).repeat(4, 1).repeat(4, 2)
    if base["designs"][0]["intact_columns"] != 8 or inner.shape != (32, 32, 32):
        raise ValueError("Expected the refined through-thickness reference design")
    c = base["test_conditions"]
    sigmas = np.array([base["scenario_ionic_conductivity_S_cm"][phase]
                      for phase in ("LiF", "beta_Li3N", "Li2O")])
    nominal = refined["results"]["LiF_001_beta_c_through"]["0"]["by_grid"]["32"]["film_ASR_ohm_cm2"]
    ext_contacts = c["assumed_sum_contact_ASR_ohm_cm2"] / 2
    replay = film_asr(inner, sigmas, c, c["assumed_outer_sigma_S_cm"], (ext_contacts, 0., ext_contacts))
    if not np.isclose(nominal, replay, rtol=1e-9):
        raise ValueError("Base transport replay differs")
    zero = (0., 0., 0.)
    direct = evaluate(inner, c["outer_nm"], sigmas, 1e-5, (0., 1., 0.), c["inner_nm"])
    iterative = film_asr(inner, sigmas, c, 1e-5, (0., 1., 0.))
    if not np.isclose(direct, iterative, rtol=1e-8):
        raise ValueError("Direct junction control differs from the iterative solver")
    rows = []
    for beta_scale in (0.1, 1., 10.):
        inputs = sigmas * np.array([1., beta_scale, 1.])
        for outer in (c["assumed_outer_sigma_S_cm"], 1e-6, 1e-5, 1e-4):
            ideal = film_asr(inner, inputs, c, outer, zero)
            ceilings = {name: limit(inner, inputs, c, outer, ideal, j) for j, name in enumerate(JUNCTIONS)}
            split = film_asr(inner, inputs, c, outer, (ext_contacts, 0., ext_contacts))
            rows.append(dict(beta_sigma_S_cm=float(inputs[1]), outer_sigma_S_cm=outer,
                             ideal_contact_ASR_ohm_cm2=ideal,
                             nominal_split_external_contacts_ASR_ohm_cm2=split,
                             one_junction_at_a_time_local_ASR_ceiling_ohm_cm2=ceilings))
            print(inputs[1], outer, ideal, ceilings, flush=True)
    result = dict(
        scope="32-cubed retained inner geometry with uninterrupted nitride columns, uniform 20 nm outer film, "
              "Ohmic coefficients, and local contact resistance at one full-plane junction at a time. "
              "Contact limits cannot be added or taken simultaneously. Conductivities are scenario inputs.",
        source_geometry_sha256=sha(bank), source_refinement_sha256=sha(refinement),
        source_transport_sha256=sha(blockage), phase_fractions=base["phase_fractions"], test_conditions=c,
        solver_controls=dict(archived_external_contact_ASR_ohm_cm2=nominal, replay_ASR_ohm_cm2=replay,
                             direct_single_internal_junction_ASR_ohm_cm2=direct,
                             iterative_single_internal_junction_ASR_ohm_cm2=iterative),
        rows=rows, qualified_candidates=[],
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
