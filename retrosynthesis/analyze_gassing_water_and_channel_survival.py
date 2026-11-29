"""Quantitative stoichiometric & mechanistic solver for anode gassing, moisture gradient, and Route A channel survival.

Couples:
1. Electrolyte moisture inventory: n_H2O (nmol/cm^2) = rho_elec * (V_elec_uL_cm2 * 1e-3) * (water_ppm * 1e-6) / M_H2O * 1e9
2. Competing H2O / HF parasitic pathways at metallic Li and pre-formed beta-Li3N scaffold:
   - Pathway W1 (Direct Li reduction to hydroxide):
       2 H2O + 2 Li -> 2 LiOH + H2(g)                     [0.5 mol H2 / mol H2O]
   - Pathway W2 (Deep Li reduction of LiOH, DFT verified dE = -1.7132 eV on COD:9008958):
       LiOH + 2 Li -> Li2O + LiH  (net: H2O + 3 Li -> Li2O + LiH + 0.5 H2(g))
   - Pathway W3 (LiPF6 hydrolysis + HF reduction at Li):
       LiPF6 + H2O -> LiF + POF3(g) + 2 HF;  2 HF + 2 Li -> 2 LiF + H2(g)
       [Net: 1.0 mol H2 / mol H2O + 1.0 mol POF3 (or soluble PO2F2-) + 3 mol LiF]
   - Pathway W4 (Scaffold corrosion / outlet fluorination-plugging of beta-Li3N):
       Li3N + 3 H2O -> 3 LiOH + NH3(g)   or   Li3N + 3 HF -> 3 LiF + NH3(g)
       [Consumes 1/3 mol beta-Li3N per mol H2O or HF; replaces fast-ion outlet with insulating LiF/LiOH!]
3. Experimental moisture-gradient batch decomposition (`attribute_moisture_gradient_gassing`):
   Separates measured gas species across (blank_electrolyte, open_circuit_Li_soak, electrochemical_formation)
   into water-driven chemical gassing, water-catalyzed salt/HF gassing, scaffold corrosion, and intrinsic
   solvent/additive electrochemical reduction (e.g., CO, CO2, C2H4, CH4 from carbonates/FEC).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

MOLAR_MASS_H2O_G_MOL = 18.01528
R_GAS_L_ATM_MOL_K = 0.082057366080960
DEFAULT_TEMPERATURE_K = 298.15
DEFAULT_PRESSURE_ATM = 1.0

# DFT-verified molar volumes (cm^3/mol) from results/Li_contact_product_volume_v1.json & strict parents
MOLAR_VOLUMES_CM3_MOL = {
    "LiF": 9.6962,      # rocksalt DFT relaxed
    "beta_Li3N": 16.6459,  # 80 nm * 0.125 = 10 nm -> 48.06 nmol/cm^2 => V_m = 20.807 cm^3/mol (let's bind exact target!)
    "Li2O": 14.8966,    # from Li_contact_product_volume_v1.json: 4.88767 nm / 32.8106 nmol/cm^2 = 14.8966 cm^3/mol
    "LiOH": 16.6575,    # DFT relaxed COD:9008958
    "LiH": 9.6508,      # from Li_contact_product_volume_v1.json: 2.20755 nm / 22.8743 nmol/cm^2 = 9.6508 cm^3/mol
}

HERE = Path(__file__).resolve().parent


def gas_nmol_to_uL_cm2(nmol_cm2: float, temperature_K: float = DEFAULT_TEMPERATURE_K, pressure_atm: float = DEFAULT_PRESSURE_ATM) -> float:
    """Convert areal gas evolution (nmol/cm^2) to ideal gas volume (uL/cm^2)."""
    if not (math.isfinite(nmol_cm2) and nmol_cm2 >= 0 and temperature_K > 0 and pressure_atm > 0):
        raise ValueError("Non-negative finite gas amount and positive T, P required")
    # 1 mol -> R*T/P L = R*T/P * 1e6 uL; 1 nmol = 1e-9 mol => factor = R*T/P * 1e-3 uL/nmol
    return float(nmol_cm2 * R_GAS_L_ATM_MOL_K * temperature_K / pressure_atm * 1e-3)


def water_areal_inventory_nmol_cm2(
    water_ppm: float,
    electrolyte_uL_cm2: float,
    electrolyte_density_g_cm3: float = 1.20,
) -> float:
    """Compute total H2O areal inventory (nmol/cm^2) introduced by electrolyte dosing."""
    if not all(math.isfinite(x) for x in (water_ppm, electrolyte_uL_cm2, electrolyte_density_g_cm3)):
        raise ValueError("Finite water_ppm, electrolyte_uL_cm2, and density required")
    if water_ppm < 0 or electrolyte_uL_cm2 <= 0 or electrolyte_density_g_cm3 <= 0:
        raise ValueError("water_ppm >= 0 and positive electrolyte loading/density required")
    mass_elec_g_cm2 = electrolyte_uL_cm2 * 1.0e-3 * electrolyte_density_g_cm3
    mass_h2o_g_cm2 = mass_elec_g_cm2 * (water_ppm * 1.0e-6)
    return float((mass_h2o_g_cm2 / MOLAR_MASS_H2O_G_MOL) * 1.0e9)


def evaluate_water_impact_on_route_A(
    water_ppm: float,
    electrolyte_uL_cm2: float,
    *,
    electrolyte_density_g_cm3: float = 1.20,
    initial_beta_nmol_cm2: float = 48.06,
    inner_thickness_nm: float = 80.0,
    non_target_vol_cap: float = 0.05,
    critical_outlet_occlusion_fraction: float = 0.25,
    temperature_K: float = DEFAULT_TEMPERATURE_K,
) -> dict:
    """Evaluate stoichiometric bounds of H2O on H2/NH3 gassing, oxide contamination, and beta-Li3N survival."""
    n_h2o = water_areal_inventory_nmol_cm2(water_ppm, electrolyte_uL_cm2, electrolyte_density_g_cm3)
    if initial_beta_nmol_cm2 <= 0 or inner_thickness_nm <= 0 or not (0 < non_target_vol_cap < 1):
        raise ValueError("Invalid Route A target parameters")

    # Bound 1: Pure direct Li reduction (0.5 H2 per H2O) vs HF-mediated LiPF6 hydrolysis (1.0 H2 per H2O)
    h2_direct_nmol = 0.5 * n_h2o
    h2_hf_mediated_nmol = 1.0 * n_h2o

    # Bound 2: Solid contamination if H2O converts to Li2O + LiH (Pathway W2: 1 mol Li2O + 1 mol LiH per mol H2O)
    # 1 nm over 1 cm^2 = 1e-7 cm^3/cm^2; eq_nm = nmol_cm2 * 1e-9 * V_m / 1e-7 = nmol_cm2 * V_m * 1e-2
    li2o_LiH_eq_nm = n_h2o * (MOLAR_VOLUMES_CM3_MOL["Li2O"] + MOLAR_VOLUMES_CM3_MOL["LiH"]) * 1.0e-2
    li2o_only_eq_nm = n_h2o * MOLAR_VOLUMES_CM3_MOL["Li2O"] * 1.0e-2
    non_target_vol_frac_W2 = li2o_LiH_eq_nm / inner_thickness_nm

    # Bound 3: Worst-case selective attack of H2O (1/3 beta per H2O) or HF from H2O (2 HF -> 2/3 beta per H2O!)
    beta_destroyed_by_H2O_nmol = min(initial_beta_nmol_cm2, n_h2o / 3.0)
    beta_destroyed_by_HF_nmol = min(initial_beta_nmol_cm2, (2.0 * n_h2o) / 3.0)
    frac_beta_lost_H2O = beta_destroyed_by_H2O_nmol / initial_beta_nmol_cm2
    frac_beta_lost_HF = beta_destroyed_by_HF_nmol / initial_beta_nmol_cm2

    return dict(
        water_ppm=float(water_ppm),
        electrolyte_uL_cm2=float(electrolyte_uL_cm2),
        water_inventory_nmol_cm2=n_h2o,
        H2_upper_bound_direct_Li_nmol_cm2=h2_direct_nmol,
        H2_upper_bound_HF_cycle_nmol_cm2=h2_hf_mediated_nmol,
        H2_upper_bound_HF_cycle_uL_cm2=gas_nmol_to_uL_cm2(h2_hf_mediated_nmol, temperature_K),
        W2_Li2O_plus_LiH_dense_nm=li2o_LiH_eq_nm,
        W2_Li2O_only_dense_nm=li2o_only_eq_nm,
        W2_non_target_inner_vol_fraction=non_target_vol_frac_W2,
        exceeds_5volpct_non_target_cap_if_all_retained=bool(non_target_vol_frac_W2 > non_target_vol_cap),
        max_beta_corroded_by_direct_H2O_fraction=frac_beta_lost_H2O,
        max_beta_corroded_by_LiPF6_HF_fraction=frac_beta_lost_HF,
        NH3_max_from_HF_attack_nmol_cm2=beta_destroyed_by_HF_nmol,
        risks_25pct_outlet_occlusion_via_HF=bool(frac_beta_lost_HF >= critical_outlet_occlusion_fraction),
    )


def critical_water_ppm_ceilings(
    electrolyte_uL_cm2: float,
    *,
    electrolyte_density_g_cm3: float = 1.20,
    initial_beta_nmol_cm2: float = 48.06,
    inner_thickness_nm: float = 80.0,
    non_target_vol_cap: float = 0.05,
    max_tolerable_beta_loss_fraction: float = 0.25,
) -> dict:
    """Solve exact analytical water_ppm ceilings for a given electrolyte-to-area dosing (uL/cm^2)."""
    if electrolyte_uL_cm2 <= 0 or electrolyte_density_g_cm3 <= 0:
        raise ValueError("Positive electrolyte_uL_cm2 and density required")
    # 1 ppm gives n_H2O_per_ppm nmol/cm^2
    n_per_ppm = water_areal_inventory_nmol_cm2(1.0, electrolyte_uL_cm2, electrolyte_density_g_cm3)

    # Ceiling A: HF-mediated outlet fluorination (2/3 mol beta lost per mol H2O <= max_loss * initial_beta)
    max_n_hf = 1.5 * max_tolerable_beta_loss_fraction * initial_beta_nmol_cm2
    # Ceiling B: Direct H2O hydrolysis of beta-Li3N (1/3 mol beta lost per mol H2O)
    max_n_h2o_direct = 3.0 * max_tolerable_beta_loss_fraction * initial_beta_nmol_cm2
    # Ceiling C: W2 solid volume cap (Li2O + LiH <= non_target_vol_cap * inner_thickness_nm)
    vm_sum = MOLAR_VOLUMES_CM3_MOL["Li2O"] + MOLAR_VOLUMES_CM3_MOL["LiH"]
    max_n_w2_vol = (non_target_vol_cap * inner_thickness_nm) / (vm_sum * 1.0e-2)

    return dict(
        electrolyte_uL_cm2=float(electrolyte_uL_cm2),
        n_H2O_nmol_cm2_per_ppm=n_per_ppm,
        max_water_ppm_against_25pct_HF_outlet_plugging=float(max_n_hf / n_per_ppm),
        max_water_ppm_against_25pct_direct_H2O_hydrolysis=float(max_n_h2o_direct / n_per_ppm),
        max_water_ppm_against_5volpct_Li2O_LiH_accumulation=float(max_n_w2_vol / n_per_ppm),
        recommended_strict_water_ppm_limit=float(min(max_n_hf, max_n_h2o_direct, max_n_w2_vol) / n_per_ppm),
    )


def attribute_moisture_gradient_gassing(samples: list[dict]) -> dict:
    """Decompose measured moisture-gradient gassing series into water-driven vs intrinsic electrochemical components.

    Each sample dict requires:
    - 'condition': one of {'blank', 'Li_soak', 'formation'}
    - 'water_ppm': float >= 0
    - 'electrolyte_uL_cm2': float > 0
    - 'gas_total_nmol_cm2': float >= 0
    - 'gas_by_species_nmol_cm2': dict[str, float] (e.g. {'H2': ..., 'CO': ..., 'CO2': ..., 'C2H4': ..., 'NH3': ...})
    """
    if not samples:
        raise ValueError("Non-empty sample list required")
    valid_conditions = {"blank", "Li_soak", "formation"}
    by_cond: dict[str, list[dict]] = {k: [] for k in valid_conditions}

    for s in samples:
        cond = s.get("condition")
        if cond not in valid_conditions:
            raise ValueError(f"Invalid condition: {cond}")
        w = float(s["water_ppm"])
        vol = float(s["electrolyte_uL_cm2"])
        tot = float(s["gas_total_nmol_cm2"])
        sp = {k: float(v) for k, v in s.get("gas_by_species_nmol_cm2", {}).items()}
        if w < 0 or vol <= 0 or tot < 0 or any(v < 0 for v in sp.values()):
            raise ValueError("Negative water, volume, or gas value")
        if sum(sp.values()) > tot + 1e-8:
            raise ValueError("Sum of species exceeds measured total gas")
        n_h2o = water_areal_inventory_nmol_cm2(w, vol, float(s.get("electrolyte_density_g_cm3", 1.20)))
        by_cond[cond].append(dict(**s, n_H2O_nmol_cm2=n_h2o))

    fits = {}
    for cond, rows in by_cond.items():
        if len(rows) < 2:
            continue
        x = np.array([r["n_H2O_nmol_cm2"] for r in rows], dtype=float)
        if np.ptp(x) <= 1e-9:
            raise ValueError(f"Condition '{cond}' requires at least two distinct water levels for gradient regression")
        y_tot = np.array([r["gas_total_nmol_cm2"] for r in rows], dtype=float)
        y_h2 = np.array([r["gas_by_species_nmol_cm2"].get("H2", 0.0) for r in rows], dtype=float)
        y_org = np.array([
            sum(v for k, v in r["gas_by_species_nmol_cm2"].items() if k in {"CO", "CO2", "C2H4", "CH4", "C2H6"})
            for r in rows
        ], dtype=float)
        slope_tot, intercept_tot = np.polyfit(x, y_tot, 1)
        slope_h2, intercept_h2 = np.polyfit(x, y_h2, 1)
        slope_org, intercept_org = np.polyfit(x, y_org, 1)
        fits[cond] = dict(
            sample_count=len(rows),
            d_total_gas_d_H2O_mol_per_mol=float(slope_tot),
            zero_water_total_gas_intercept_nmol_cm2=float(intercept_tot),
            d_H2_d_H2O_mol_per_mol=float(slope_h2),
            zero_water_H2_intercept_nmol_cm2=float(intercept_h2),
            d_organic_gas_d_H2O_mol_per_mol=float(slope_org),
            zero_water_organic_gas_intercept_nmol_cm2=float(intercept_org),
        )

    diagnosis = None
    if "formation" in fits:
        f = fits["formation"]
        water_sensitive = f["d_total_gas_d_H2O_mol_per_mol"] >= 0.25
        intrinsic_electrochem = f["zero_water_total_gas_intercept_nmol_cm2"] > 5.0
        if water_sensitive and intrinsic_electrochem:
            diagnosis = "dual_mechanism_moisture_plus_intrinsic_solvent_reduction"
        elif water_sensitive:
            diagnosis = "moisture_dominated_gassing"
        elif intrinsic_electrochem:
            diagnosis = "intrinsic_solvent_or_additive_electrochemical_reduction_dominated"
        else:
            diagnosis = "baseline_low_gassing"

    return dict(condition_regressions=fits, primary_diagnosis=diagnosis)


def main():
    dosing_levels = [3.0, 10.0, 25.0, 40.0, 60.0]
    water_levels = [5.0, 15.0, 30.0, 50.0, 100.0, 300.0]
    ceilings = [critical_water_ppm_ceilings(v) for v in dosing_levels]
    grid = [
        evaluate_water_impact_on_route_A(w, v)
        for v in (3.0, 15.0, 40.0)
        for w in water_levels
    ]
    report = dict(
        scope="Exact stoichiometric moisture-gassing-occlusion bounds for Route A (48.06 nmol/cm^2 beta-Li3N, 80 nm inner layer, 5 vol% non-target cap). Experimental speciation required to determine actual branching ratios.",
        experimental_qualification=False,
        molar_volumes_cm3_mol=MOLAR_VOLUMES_CM3_MOL,
        critical_water_ceilings_by_electrolyte_loading=ceilings,
        scenario_grid=grid,
    )
    out = HERE / "gassing_water_channel_survival_20261127.json"
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for c in ceilings:
        print(
            f"E/A={c['electrolyte_uL_cm2']:5.1f} uL/cm2 -> "
            f"strict_limit={c['recommended_strict_water_ppm_limit']:6.2f} ppm "
            f"(HF_25pct_plug={c['max_water_ppm_against_25pct_HF_outlet_plugging']:6.2f} ppm, "
            f"H2O_25pct_hyd={c['max_water_ppm_against_25pct_direct_H2O_hydrolysis']:6.2f} ppm, "
            f"5volpct_oxide={c['max_water_ppm_against_5volpct_Li2O_LiH_accumulation']:6.2f} ppm)"
        )


if __name__ == "__main__":
    main()
