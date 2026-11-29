"""Refine representative blockage masks without changing their physical geometry."""

import json

import numpy as np

from screen_partial_SEI_blockage_mechanics import OUT as COARSE, evaluate
from screen_partial_SEI_channel_blockage import OUT as BANK, SOURCE, sha, solve
from screen_ternary_oxide_location import orientation_cases

OUT = BANK / "mechanical_transport_refinement.json"


def main():
    source_path = SOURCE / "comparison.json"
    transport_path = BANK / "comparison.json"
    source = json.loads(source_path.read_bytes())
    transport = json.loads(transport_path.read_bytes())
    coarse = json.loads(COARSE.read_bytes())
    mask_path = BANK / transport["voxel_and_flux_archive"]
    for path, key in ((source_path, "elastic_source_sha256"), (transport_path, "transport_source_sha256"),
                      (mask_path, "mask_archive_sha256")):
        if sha(path) != coarse[key]:
            raise ValueError(f"Source changed: {path}")
    with np.load(mask_path, allow_pickle=False) as archive:
        masks = archive["phase_index_zyx"]

    base = np.array([phase["Cij_GPa"] for phase in source["phase_elastic_evidence"]])
    tensors = {"LiF_001_beta_c_through": base,
               "LiF_111_beta_c_through": orientation_cases(base)["LiF_111_beta_c_through"]}
    sigmas = np.array([transport["scenario_ionic_conductivity_S_cm"][phase]
                      for phase in ("LiF", "beta_Li3N", "Li2O")])
    conditions = transport["test_conditions"]
    current = transport["current_mA_cm2"]
    # Retain both extremes, the previous seven-interruption sentinel, and the
    # apparent stiffness winner for each texture on the coarse grid.
    selection = {
        name: sorted({0, 127, 255, max(data["per_mask"], key=lambda row: row["E_z_GPa"])["mask_id"]})
        for name, data in coarse["results"].items()
    }
    ionic = {}
    output = {}
    for texture, ids in selection.items():
        data = coarse["results"][texture]
        comparisons = {}
        for index in ids:
            by_grid = {"8": data["per_mask"][index]}
            for size in (16, 32):
                ratio = size // 8
                mask = masks[index].repeat(ratio, 0).repeat(ratio, 1).repeat(ratio, 2)
                if (index, size) not in ionic:
                    ionic[index, size] = solve(mask, sigmas, conditions, current, explicit_outer=True)[0]
                row = evaluate(mask, tensors[texture], ionic[index, size])
                if size == 16 and str(index) in data["refined_sentinels"]:
                    for key, expected in data["refined_sentinels"][str(index)].items():
                        if not np.isclose(row[key], expected, rtol=1e-9, atol=1e-10):
                            raise ValueError(f"Fine-grid replay differs for {texture}, {index}, {key}")
                previous = by_grid[str(size // 2)]
                # Periodic trilinear FE spaces are nested on exact subdivision.
                if row["E_z_GPa"] > previous["E_z_GPa"] + 1e-7:
                    raise ValueError(f"Refinement increased variational stiffness: {texture}, {index}")
                by_grid[str(size)] = row
            comparisons[index] = dict(
                blocked_columns=data["per_mask"][index]["blocked_columns"], by_grid=by_grid,
                E_z_change_16_to_32_GPa=by_grid["32"]["E_z_GPa"] - by_grid["16"]["E_z_GPa"],
                E_z_difference_from_unblocked_mask_32_GPa=(
                    0.0 if index == 0 else by_grid["32"]["E_z_GPa"] - comparisons[0]["by_grid"]["32"]["E_z_GPa"]
                ),
            )
            print(texture, index, by_grid["32"]["E_z_GPa"], by_grid["32"]["film_ASR_ohm_cm2"], flush=True)
        output[texture] = comparisons
    report = dict(
        scope="Exact subdivision of selected 8-cubed voxel geometries, with periodic elasticity and independent "
              "spatial ion transport at each grid. Grid shifts are resolution diagnostics, not error bounds. "
              "Stress diagnostics do not establish a fracture or yield criterion.",
        coarse_report_sha256=sha(COARSE), geometry_archive_sha256=sha(mask_path),
        phase_fractions=coarse["phase_fractions"], test_conditions=conditions, results=output,
        qualified_candidates=[],
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
