"""Compare the audited size23 and size80 Li2O saddle geometries and forces."""

import hashlib
import json
from pathlib import Path

import numpy as np
from ase.geometry import find_mic


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/Li2O_matched_size_raw_20261124/Li2O_matched_size_raw_audit_20261124.json"
OUT = ROOT / "results/Li2O_saddle_size_geometry_20261125.json"


def compare(case):
    initial = case["calls"]["initial"]
    saddle = case["calls"]["saddle"]
    cell = np.asarray(initial["cell_A"])
    symbols = np.asarray(initial["symbols"])
    if not np.array_equal(symbols, saddle["symbols"]) or not np.allclose(cell, saddle["cell_A"], atol=1e-9, rtol=0):
        raise ValueError("Expected matching cell and ordered atoms")
    if initial["actual_kmesh"] != saddle["actual_kmesh"]:
        raise ValueError("Frozen settings differ within one supercell")
    origin = np.asarray(initial["positions_A"])
    target = np.asarray(saddle["positions_A"])
    movement, distance = find_mic(target - origin, cell, pbc=True)
    hop = int(np.argmax(distance))
    if symbols[hop] != "Li":
        raise ValueError("Largest displacement must be a Li atom")
    neighborhood = {}
    for element in sorted(set(symbols)):
        indices = np.flatnonzero((symbols == element) & (np.arange(len(symbols)) != hop))
        _, radial = find_mic(origin[indices] - origin[hop], cell, pbc=True)
        order = np.argsort(radial)[:4]
        neighborhood[element] = {
            "max_other_displacement_A": float(distance[indices].max()),
            "nearest_to_hopping_Li_initial_A": radial[order].tolist(),
            "nearest_atoms_displacement_A": distance[indices[order]].tolist(),
        }
    direction = movement[hop] / distance[hop]
    max_force = lambda call: float(np.linalg.norm(call["forces_eV_A"], axis=1).max())
    return dict(
        hop_atom_zero_based=hop, Li_initial_to_saddle_displacement_A=float(distance[hop]),
        initial_force_max_eV_A=max_force(initial), saddle_force_max_eV_A=max_force(saddle),
        hopping_Li_saddle_force_component_along_chord_eV_A=float(np.dot(saddle["forces_eV_A"][hop], direction)),
        signed_frozen_energy_difference_eV=saddle["energy_eV"] - initial["energy_eV"],
        nearby_atoms=neighborhood, source_XML_sha256=[initial["XML_sha256"], saddle["XML_sha256"]],
    )


if __name__ == "__main__":
    payload = SOURCE.read_bytes()
    report = json.loads(payload)
    cases = {case: compare(row) for case, row in report["audited_cases"].items()}
    assert set(cases) == {"size23", "size80"}
    assert np.isclose(cases["size23"]["signed_frozen_energy_difference_eV"]
                      - cases["size80"]["signed_frozen_energy_difference_eV"],
                      report["matched_size_small_minus_large_frozen_energy_difference_eV"], atol=1e-12, rtol=0)
    data = dict(source_audit_sha256=hashlib.sha256(payload).hexdigest(), cases=cases,
                scope="Fixed-cell minimum-image displacement from initial geometry to sampled saddle. Finite-size and image relaxation effects are not separated.")
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(cases, ensure_ascii=False))
