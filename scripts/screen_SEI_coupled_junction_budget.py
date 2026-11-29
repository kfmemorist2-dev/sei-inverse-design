"""Calculate the residual internal ionic ASR allowance with both terminals present."""

import json

import numpy as np
from scipy.optimize import brentq

from screen_partial_SEI_channel_blockage import OUT as BANK, sha
from screen_SEI_junction_ASR_limits import OUT as LIMITS, film_asr

OUT = BANK / "coupled_junction_budget_32.json"


def allowance(asr, budget):
    baseline = asr(0.)
    if baseline > budget:
        return baseline, None
    ceiling = brentq(lambda x: asr(x) - budget, 0., budget, xtol=1e-8)
    if abs(asr(ceiling) - budget) > 2e-6:
        raise ValueError("Internal junction threshold did not reproduce the budget")
    return baseline, ceiling


def main():
    transport = BANK / "comparison.json"
    data = json.loads(transport.read_bytes())
    limits = json.loads(LIMITS.read_bytes())
    geometry = BANK / data["voxel_and_flux_archive"]
    if sha(transport) != limits["source_transport_sha256"] or sha(geometry) != limits["source_geometry_sha256"]:
        raise ValueError("Inputs differ from the independently checked junction sweep")
    c = data["test_conditions"]
    budget = c["film_budget_ohm_cm2"]
    with np.load(geometry, allow_pickle=False) as npz:
        inner = npz["phase_index_zyx"][0].repeat(4, 0).repeat(4, 1).repeat(4, 2)
    sigmas = np.array([data["scenario_ionic_conductivity_S_cm"][phase]
                      for phase in ("LiF", "beta_Li3N", "Li2O")])
    rows = []
    # Hold the two terminal ASRs equal to isolate the residual allowance.
    for ref in limits["rows"]:
        if ref["beta_sigma_S_cm"] != sigmas[1]:
            continue
        outer = ref["outer_sigma_S_cm"]
        prior = ref["one_junction_at_a_time_local_ASR_ceiling_ohm_cm2"]["inner_outer"]
        for terminal in (0., 0.25, 0.5, 1.):
            def asr(internal):
                return film_asr(inner, sigmas, c, outer, (terminal, internal, terminal))

            baseline, ceiling = allowance(asr, budget)
            if terminal == 0. and (ceiling is None) != (prior is None):
                raise ValueError("Ideal-terminal feasibility differs from the earlier result")
            if terminal == 0. and prior is not None and not np.isclose(ceiling, prior, atol=1e-7):
                raise ValueError("Ideal-terminal threshold differs from the earlier result")
            if terminal == 1. and not np.isclose(
                    baseline, ref["nominal_split_external_contacts_ASR_ohm_cm2"], rtol=1e-9):
                raise ValueError("Coupled solver failed the nominal-terminal replay")
            rows.append(dict(
                outer_sigma_S_cm=outer, each_external_local_ASR_ohm_cm2=terminal,
                film_ASR_with_ideal_internal_junction_ohm_cm2=baseline,
                remaining_internal_local_ASR_ohm_cm2=ceiling,
            ))
            print(outer, terminal, baseline, ceiling, flush=True)
    if len(rows) != 16:
        raise ValueError("Incomplete coupled contact matrix")
    report = dict(scope="Steady Ohmic transport for mask 0, fixed phase conductivity scenarios, identical "
                        "local resistance at both external terminals and one uniform internal junction. "
                        "The allowable internal ASR is conditional on both terminal ASRs.",
                  source_limits_sha256=sha(LIMITS), source_geometry_sha256=sha(geometry),
                  phase_fractions=data["phase_fractions"], test_conditions=c, rows=rows,
                  measured_contact_parameters=False, qualified_candidates=[])
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
