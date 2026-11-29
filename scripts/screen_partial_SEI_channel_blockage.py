"""Enumerate all partial Li2O interruptions of the eight reference nitride columns."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from evaluate_sei_contact_flux import flux_statistics
from screen_ternary_oxide_location import spans_thickness

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/ternary_LiF_beta_Li3N_Li2O_v1"
OUT = ROOT / "results/ternary_partial_channel_blockage_v1"
ASSUMED_OXIDE_SIGMA = 1e-9


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_mask(report, identifier):
    row = next(record for record in report["designs"] if record["id"] == identifier)
    path = SOURCE / row["voxel_file"]
    if sha(path) != row["voxel_sha256"]:
        raise ValueError(f"Voxel bytes differ: {identifier}")
    with np.load(path, allow_pickle=False) as source:
        return source["phase_index_zyx"]


def oxide_masks(base):
    n = base.shape[0]
    z, y, x = np.indices(base.shape)
    plane = n // 2
    paths = np.argwhere(base[plane] == 1)
    if base.shape != (8, 8, 8) or len(paths) != 8 or not np.array_equal(base, np.broadcast_to(base[plane], base.shape)):
        raise ValueError("Expected eight independent straight starting channels")
    distance = sum((axis - (n - 1) / 2) ** 2 for axis in (z, y, x))
    rank = np.argsort(distance.ravel(), kind="stable")
    sites = rank[((base == 0) & (z != 2)).ravel()[rank]]
    total_oxide = 3 * len(paths)
    for key in range(1 << len(paths)):
        blocked = [index for index in range(len(paths)) if key & (1 << index)]
        voxels = base.copy()
        for index in blocked:
            iy, ix = paths[index]
            voxels[plane, iy, ix] = 2
            offset_x = (ix + 1) % n
            if voxels[2, iy, offset_x] != 0:
                raise ValueError("Cannot preserve displaced nitride volume")
            voxels[2, iy, offset_x] = 1
        voxels.ravel()[sites[:total_oxide - len(blocked)]] = 2
        assert np.bincount(voxels.ravel(), minlength=3).tolist() == [424, 64, 24]
        assert np.array_equal(voxels[0], base[0]) and np.array_equal(voxels[-1], base[-1])
        assert int(np.count_nonzero(np.all(voxels == 1, axis=0))) == len(paths) - len(blocked)
        assert spans_thickness(voxels) == (len(blocked) < len(paths))
        yield key, blocked, voxels


def solve(mask, sigmas, conditions, current, explicit_outer):
    spacing = conditions["inner_nm"] * 1e-7 / mask.shape[0]
    outer_nm = conditions["outer_nm"]
    sigma_outer = conditions["assumed_outer_sigma_S_cm"]
    interface = conditions["assumed_sum_contact_ASR_ohm_cm2"]
    field = sigmas[mask]
    if explicit_outer:
        count = round(outer_nm * 1e-7 / spacing)
        assert np.isclose(count * spacing, outer_nm * 1e-7)
        field = np.concatenate((field, np.full((count, *field.shape[1:]), sigma_outer)))
        upper_terminal = interface / 2
        effective, inlet, outlet = conductivity(
            field, axis=0, voxel_cm=spacing, terminal_asr=(upper_terminal, upper_terminal), return_flux=True,
        )
        asr = field.shape[0] * spacing / effective
    else:
        effective, inlet, outlet = conductivity(field, axis=0, return_flux=True)
        asr = field.shape[0] * spacing / effective + outer_nm * 1e-7 / sigma_outer + interface
    if np.min(inlet) < 0 or np.min(outlet) < 0:
        raise ValueError("Unexpected negative boundary current")
    return dict(
        film_ASR_ohm_cm2=asr, budget_pass=bool(asr <= conditions["film_budget_ohm_cm2"]),
        Li_side_flux=flux_statistics(inlet, current),
        opposite_terminal_flux=flux_statistics(outlet, current),
        # The selected trace is still on the Li-side where deposition occurs.
        Li_side_beta_flux_fraction=float(inlet[mask[0] == 1].sum() / inlet.sum()),
    ), inlet / inlet.mean(), outlet / outlet.mean()


def ranges(rows, key, nested=None):
    values = [row[key][nested] if nested is not None else row[key] for row in rows]
    return [min(values), max(values)]


def spatial_requirements(mask, sigmas, conditions, current):
    minimum, maximum = conditions["assumed_outer_sigma_S_cm"], 1e-4
    budget = conditions["film_budget_ohm_cm2"]
    results = {}
    for terminals in (0.0, conditions["assumed_sum_contact_ASR_ohm_cm2"]):
        def asr(log_sigma):
            updated = dict(conditions, assumed_outer_sigma_S_cm=10**log_sigma,
                           assumed_sum_contact_ASR_ohm_cm2=terminals)
            return solve(mask, sigmas, updated, current, explicit_outer=True)[0]["film_ASR_ohm_cm2"]

        bounds = np.log10([minimum, maximum])
        low, high = (asr(value) for value in bounds)
        assert low >= high
        crossing = None
        if low > budget >= high:
            crossing_log = brentq(lambda value: asr(value) - budget, *bounds, xtol=1e-6)
            crossing = 10**crossing_log
            assert abs(asr(crossing_log) - budget) < 1e-4
        results[str(terminals)] = dict(
            tested_outer_sigma_range_S_cm=[minimum, maximum],
            ASR_at_reference_outer_conductivity_ohm_cm2=low,
            ASR_at_upper_scenario_conductivity_ohm_cm2=high,
            required_outer_sigma_for_ASR_budget_S_cm=crossing,
            ASR_budget_met_at_reference=bool(low <= budget),
            ASR_budget_met_somewhere_in_tested_range=bool(high <= budget),
        )
    return results


def main():
    source = SOURCE / "comparison.json"
    report = json.loads(source.read_bytes())
    conditions = report["test_conditions"]
    prior = report["reference_ionic_inputs"]
    sigmas = np.array([prior["LiF"]["sigma_S_cm"], prior["beta_Li3N"]["sigma_S_cm"], ASSUMED_OXIDE_SIGMA])
    target_path = ROOT / "config/sei_inverse_targets_v1.json"
    target = json.loads(target_path.read_bytes())
    current = target["current_density_mA_cm2"]
    assert target["sei_polarization_budget_mV"] / current == conditions["film_budget_ohm_cm2"]
    base = load_mask(report, "binary_columns")
    OUT.mkdir(exist_ok=True)
    models = []
    banks = []
    flux_maps = []
    for key, blocked, mask in oxide_masks(base):
        lumped, li, opposite = solve(mask, sigmas, conditions, current, explicit_outer=False)
        spatial, li_spatial, opposite_spatial = solve(mask, sigmas, conditions, current, explicit_outer=True)
        banks.append(mask)
        flux_maps.append(((li, opposite), (li_spatial, opposite_spatial)))
        models.append(dict(mask_id=key, occluded_columns=blocked, intact_columns=8-len(blocked),
                           lumped=lumped, spatial=spatial))
    assert len(models) == 256 and models[0]["intact_columns"] == 8 and models[-1]["intact_columns"] == 0
    assert np.array_equal(banks[0], load_mask(report, "oxide_in_matrix_3"))
    assert np.array_equal(banks[-1], load_mask(report, "oxide_interrupts_columns_3"))
    for name, index in (("oxide_in_matrix_3", 0), ("oxide_interrupts_columns_3", 255)):
        row = next(row for row in report["designs"] if row["id"] == name)
        old = next(sample for sample in row["ionic_sensitivity"]["sampled"]
                   if sample["oxide_sigma_assumed_S_cm"] == ASSUMED_OXIDE_SIGMA)
        assert np.isclose(models[index]["lumped"]["film_ASR_ohm_cm2"], old["film_ASR_ohm_cm2"], rtol=1e-9)

    summary = {}
    for key in ("lumped", "spatial"):
        summary[key] = {}
        for intact in range(9):
            subset = [row[key] for row in models if row["intact_columns"] == intact]
            summary[key][intact] = dict(
                placements=len(subset), passing=sum(row["budget_pass"] for row in subset),
                film_ASR_range_ohm_cm2=ranges(subset, "film_ASR_ohm_cm2"),
                Li_terminal_peak_mA_cm2_range=ranges(subset, "Li_side_flux", "peak_mA_cm2"),
                effective_Li_terminal_area_fraction_range=ranges(subset, "Li_side_flux", "effective_area_fraction"),
            )
    checks = {}
    for key in (0, 127, 255):
        mask = banks[key]
        for axis in range(3):
            mask = np.repeat(mask, 2, axis=axis)
        checks[key] = dict(
            grid=list(mask.shape),
            lumped=solve(mask, sigmas, conditions, current, explicit_outer=False)[0],
            spatial=solve(mask, sigmas, conditions, current, explicit_outer=True)[0],
            explicit_outer_conductivity_requirements=spatial_requirements(mask, sigmas, conditions, current),
        )
    archive = OUT / "voxel_and_flux_bank.npz"
    np.savez_compressed(archive, phase_index_zyx=np.asarray(banks), normalized_flux=np.asarray(flux_maps),
                        cases=["lumped", "spatial"], terminals=["Li_side", "opposite"])
    result = dict(
        source_model_sha256=sha(source), target_sha256=sha(target_path),
        voxel_and_flux_archive=archive.name, archive_sha256=sha(archive),
        phase_fractions={"LiF": .828125, "beta_Li3N": .125, "Li2O": .046875},
        scenario_ionic_conductivity_S_cm=dict(zip(("LiF", "beta_Li3N", "Li2O"), sigmas)),
        test_conditions=conditions, current_mA_cm2=current,
        scope="Lumped: add outer film and contacts after solving inner transport. Spatial: solve outer voxels "
              "and a fixed local ASR at each terminal. Both assume ideal internal contacts. Fluxes describe "
              "steady linear ionic transport. No metal deposition or electronic leakage calculated.",
        by_intact_count=summary, designs=models, fixed_geometry_16_voxel_refinements=checks,
    )
    (OUT / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for key, rows in summary.items():
        print(key, {i: row["passing"] for i, row in rows.items()})


if __name__ == "__main__":
    main()
