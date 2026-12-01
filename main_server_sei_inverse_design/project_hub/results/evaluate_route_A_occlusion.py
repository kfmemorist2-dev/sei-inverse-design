"""Stress-test the retained beta network at the fluorinated inner/outer boundary."""

import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import label


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "sei_inverse_design/deployment/beta_directional_transport_v1"
sys.path.insert(0, str(SOURCE))
from network_solver import conductivity, solve_voltage


def redistribute_outlet(inner, count):
    """Replace outlet beta with LiF and move the same beta volume to isolated sites."""
    modified = inner.copy()
    plane = modified[-1]
    beta = np.argwhere(plane == 1)
    if count:
        selected = beta[np.linspace(0, len(beta) - 1, count, dtype=int)]
        plane[tuple(selected.T)] = 0
        # Keep relocated material separated from the original backbone below.
        candidates = np.argwhere((inner[-1] == 0) & (inner[-2] == 0))
        candidates = [tuple(p) for p in candidates if np.abs(beta - p).sum(axis=1).min() > 1]
        if len(candidates) < count:
            raise ValueError("Not enough isolated outlet sites")
        for position in candidates[:count]:
            plane[position] = 1
    if not np.array_equal(inner.sum(axis=(1, 2)), modified.sum(axis=(1, 2))):
        raise ValueError("Redistribution changed the depth composition")
    return modified


def measure(inner, grid, outer_sigma, conditions, phases):
    refined = inner.repeat(grid // 8, 0).repeat(grid // 8, 1).repeat(grid // 8, 2)
    dz_cm = conditions["inner_nm"] * 1e-7 / grid
    outer_planes = round(conditions["outer_nm"] * 1e-7 / dz_cm)
    film = np.concatenate((refined, np.full((outer_planes, grid, grid), 2)))
    phase_sigma = np.array([phases["LiF_ionic_sigma_S_cm"], phases["beta_baseline_ionic_sigma_S_cm"], outer_sigma])
    sigma_eff, inlet, _ = conductivity(
        phase_sigma[film], 0, phase=film, voxel_cm=dz_cm, return_flux=True,
        terminal_asr=(.1 * (refined[0] == 1), 0), interface_pairs_asr={(1, 2): .1},
        linear_solver=solve_voltage,
    )
    asr = film.shape[0] * dz_cm / sigma_eff + conditions["assumed_sum_contact_ASR_ohm_cm2"]
    return dict(grid=grid, outer_sigma_S_cm=outer_sigma, ASR_ohm_cm2=asr,
                inlet_peak_to_mean=float(inlet.max()/inlet.mean()),
                scenario_ASR_pass=asr <= conditions["film_budget_ohm_cm2"])


def main():
    manifest_path = SOURCE / "manifest.json"
    manifest = json.loads(manifest_path.read_bytes())
    conditions = manifest["conditions"]
    designs = []
    for phases in (c for c in manifest["cases"] if c["id"].endswith("/isotropic") and c["mask"] in {"columns.npz", "in_plane_ribbons.npz"}):
        mask_path = SOURCE / phases["mask"]
        digest = hashlib.sha256(mask_path.read_bytes()).hexdigest()
        if digest != manifest["files"][phases["mask"]]:
            raise ValueError(f"Mask digest changed: {mask_path}")
        with np.load(mask_path, allow_pickle=False) as archive:
            base = archive["phase_index_zyx"]
        if base.shape != (8, 8, 8) or not np.isin(base, [0, 1]).all() or not np.all(base.sum(axis=(1, 2)) == 8):
            raise ValueError("Expected the 12.5 vol% binary reference with 8 beta voxels per plane")
        for count in (0, 2, 4, 6, 8):
            inner = redistribute_outlet(base, count)
            labels, _ = label(inner == 1)
            spanning = (set(labels[0].flat) & set(labels[-1].flat)) - {0}
            active = np.isin(labels, list(spanning))
            cases = [measure(inner, grid, outer, conditions, phases)
                     for grid in (16, 32, 48) for outer in (1e-6, 2e-6)]
            if count == 4:
                cases.append(measure(inner, 64, 2e-6, conditions, phases))
            designs.append(dict(topology=mask_path.stem, outlet_beta_relocated_fraction=count/8,
                                beta_fraction=float(inner.mean()), mask_sha256=digest,
                                beta_flat_indices=np.flatnonzero(inner).tolist(),
                                beta_spanning_fraction=float(active.sum()/inner.sum()),
                                connected_outlet_area_fraction=float(active[-1].mean()),
                                spanning_components=len(spanning), ionic=cases))
        family = designs[-5:]
        assert family[0]["beta_spanning_fraction"] == 1 and family[-1]["beta_spanning_fraction"] == 0
    document = dict(status="fixed_composition_transport_sensitivity", experimental_validation=False,
                    source_manifest_sha256=hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
                    inner_nm=conditions["inner_nm"], outer_nm=conditions["outer_nm"],
                    beta_sigma_S_cm=phases["beta_baseline_ionic_sigma_S_cm"], LiF_sigma_S_cm=phases["LiF_ionic_sigma_S_cm"],
                    local_beta_contact_each_ohm_cm2=.1, added_contact_ohm_cm2=conditions["assumed_sum_contact_ASR_ohm_cm2"],
                    ASR_budget_ohm_cm2=conditions["film_budget_ohm_cm2"], designs=designs)
    (HERE / "route_A_occlusion_20261126.json").write_text(json.dumps(document, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    for item in designs:
        print(item["topology"], item["outlet_beta_relocated_fraction"], item["connected_outlet_area_fraction"],
              [round(row["ASR_ohm_cm2"], 4) for row in item["ionic"]])


if __name__ == "__main__":
    main()
