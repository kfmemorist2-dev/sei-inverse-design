"""Join measured Route A envelopes without promoting missing observations to labels."""

import json
import math
import re
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
TARGET = json.loads((HERE / "spatial_retro_target_20261126.json").read_bytes())
CONFIG = json.loads((HERE / "target_LiF_Li3N.proposed.yaml").read_bytes())
GROUPS = {"bare_Li", "scaffold_only", "fluorination_only", "combination"}


def observed_number(value, name, *, fraction=False):
    if value is None:
        return None
    if (isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value)
            or value < 0 or fraction and value > 1):
        raise ValueError(f"Invalid numeric observation for {name}")
    return value


def compile_record(record):
    if record["schema"] != "sei_route_A_observation_v1" or record["control_group"] not in GROUPS:
        raise ValueError("Unknown specimen schema or control group")
    pre, post, process = (record[k] for k in ("before_fluorination", "after_fluorination", "process"))
    evidence = record["evidence"]
    for value in evidence.values():
        if value is not None and (not isinstance(value, dict) or not value.get("uri")
                                  or not re.fullmatch(r"[0-9a-fA-F]{64}", value.get("sha256", ""))):
            raise ValueError("Evidence needs a stable URI and SHA256")
    gas = post["gas_nmol_cm2_by_species"]
    if gas is not None:
        if not isinstance(gas, dict) or not gas or any(not isinstance(k, str) or not k.strip() for k in gas):
            raise ValueError("Require gas amounts identified by species")
        if any(observed_number(v, name) is None for name, v in gas.items()):
            raise ValueError("Unknown gas amount must not enter the measured sum")
    total_gas = observed_number(post["gas_total_nmol_cm2"], "gas_total")
    if gas and total_gas is not None and sum(gas.values()) > total_gas + 1e-8:
        raise ValueError("Identified gas exceeds the measured total")
    observed_number(process["water_ppm"], "water")
    beta_start = observed_number(pre["beta_nmol_cm2"], "initial beta inventory")
    beta_final = observed_number(post["beta_nmol_cm2"], "final beta inventory")
    retained = beta_final / beta_start if beta_start and beta_final is not None else None
    outlet_key = "beta_connected_outlet_area_fraction"
    spatial_outcomes = {}
    for stage, observations in (("before_fluorination", pre), ("after_fluorination", post)):
        outlet = observed_number(observations.get(outlet_key), outlet_key, fraction=True)
        if outlet is not None and observations["beta_spans_Li_to_outer"] is False and outlet > 0:
            raise ValueError("Positive connected outlet area is inconsistent with zero spanning paths")
        spatial_outcomes[stage] = outlet if evidence["spatial_segmentation"] else None
    spanning_volume = observed_number(post.get("beta_spanning_volume_fraction_of_beta"), "spanning beta volume", fraction=True)
    if spanning_volume and post["beta_spans_Li_to_outer"] is False:
        raise ValueError("Positive spanning beta volume is inconsistent with zero spanning paths")
    threshold = TARGET["gates"]
    phase_fractions = CONFIG["inner"]["phase_fraction"]
    gates = {}

    def numeric(key, group, predicate):
        value = observed_number(post[key], key, fraction=key.endswith("_fraction"))
        gates[key] = None if value is None or evidence[group] is None else bool(predicate(value))

    def boolean(key, group, expected):
        value = post[key]
        if value is not None and type(value) is not bool:
            raise ValueError(f"Invalid boolean observation for {key}")
        gates[key] = None if value is None or evidence[group] is None else value is expected

    for key, phase in (("beta_vol_fraction", "Li3N_beta_ideal"), ("LiF_vol_fraction", "LiF_rocksalt")):
        limits = phase_fractions[phase]
        numeric(key, "phase_and_areal_loading",
                lambda v: abs(v-limits["nominal"]) <= limits["absolute_tolerance"] + 1e-12)
    for phase, cap in threshold["product_fraction_caps"].items():
        numeric(phase + "_vol_fraction", "phase_and_areal_loading", lambda v: v <= cap)
    numeric("total_non_target_vol_fraction", "phase_and_areal_loading",
            lambda v: v <= CONFIG["inner"]["total_non_target_fraction_cap"])
    fractions = [post[k] for k in ("beta_vol_fraction", "LiF_vol_fraction", "total_non_target_vol_fraction")]
    gates["solid_volume_closed"] = None if None in fractions or evidence["phase_and_areal_loading"] is None else (
        abs(sum(fractions)-1) <= 1e-6)
    boolean("beta_phase_confirmed", "phase_and_areal_loading", True)
    boolean("beta_spans_Li_to_outer", "spatial_segmentation", True)
    boolean("outer_continuous", "spatial_segmentation", True)
    boolean("conductive_metal_spans", "spatial_segmentation", False)
    numeric("inner_E_z_GPa", "wet_mechanics", lambda v: v >= threshold["inner_E_z_min_GPa"])
    numeric("wet_outer_E_z_GPa", "wet_mechanics", lambda v: v <= threshold["outer_wet_E_z_max_GPa"])
    numeric("film_ASR_ohm_cm2", "transport", lambda v: v <= threshold["film_ASR_max_ohm_cm2"])
    numeric("electronic_leakage_A_cm2", "transport", lambda v: v <= threshold["electronic_leakage_max_A_cm2"])
    for key, expected in (("leakage_bias_V", threshold["leakage_bias_V"]),
                          ("ASR_current_density_mA_cm2", threshold["current_density_mA_cm2"])):
        target_gate = "electronic_leakage_A_cm2" if key == "leakage_bias_V" else "film_ASR_ohm_cm2"
        measured = observed_number(post[key], key)
        if measured is None or not math.isclose(measured, expected, rel_tol=1e-8):
            gates[target_gate] = None
    required_metadata = ("electrolyte_id", "fluorine_source", "formation_protocol_id", "water_ppm", "temperature_K")
    complete = bool(record["specimen_id"] and record["batch_id"] and all(process[k] is not None for k in required_metadata))
    pending = sorted(key for key, value in gates.items() if value is None)
    failed = sorted(key for key, value in gates.items() if value is False)
    measured_gate_failure = None
    if record["control_group"] == "combination":
        if failed:
            measured_gate_failure = True
        elif not pending and complete:
            measured_gate_failure = False
    return dict(
        specimen_id=record["specimen_id"], batch_id=record["batch_id"], control_group=record["control_group"],
        measured_beta_loading_ratio=retained if evidence["phase_and_areal_loading"] is not None else None,
        measured_beta_connected_outlet_area_fraction=spatial_outcomes,
        measured_beta_spanning_volume_fraction_of_beta=(spanning_volume if evidence["spatial_segmentation"] else None),
        gas_observed=gas is not None and total_gas is not None and evidence["gas_and_water"] is not None,
        measured_gate_failure=measured_gate_failure,
        candidate_gates=gates, pending=pending, failed=failed, metadata_complete=complete,
        full_experimental_qualification=None,
    )


if __name__ == "__main__":
    record = json.loads(Path(sys.argv[1]).read_bytes())
    print(json.dumps(compile_record(record), indent=2, allow_nan=False))
