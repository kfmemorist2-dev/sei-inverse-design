"""Bound electronic leakage conditionally on metal topology and phase conductivities."""
import hashlib
import json

import numpy as np
from scipy.ndimage import label

from compare_sei_3d import ROOT, conductivity
from screen_sei_inverse_design import reaction_evidence


SOURCE = ROOT / "results/sei_three_phase_transport_v6"
MESH = ROOT / "results/sei_transport_mesh_v8/summary.json"
OUT = ROOT / "results/sei_electron_leakage_v9"
GEOMETRY = "two_axis_bridge_wide_contacts"
CONTRASTS = (1e2, 1e4, 1e6)
NITRIDE_CONTRASTS = (1., 100.)
OUTER_CONTRASTS = (0.1, 1.)
LEAKAGE_FRACTION = .01
ELECTRONIC_BIAS_V = .10
METAL_VOXELS = 32


def sha(data):
    return hashlib.sha256(data).hexdigest()


def metal_scenarios(nitride):
    # The metal scenarios preserve the volume and topology of the nitride.
    # Ag displaces only the matrix or the outer phase.
    z, y, x = np.indices(nitride.shape)
    column = (y == 0) & (x == 0)
    pool = ((z % 2 == 0) & (y % 2 == 1) & (x % 2 == 1)
            & (z > 0) & (z < 16) & (~nitride))
    rng = np.random.default_rng(27)
    options = rng.permutation(np.flatnonzero(pool))
    for name, path in (
        ("dispersed_islands", np.zeros_like(nitride)),
        ("through_metal_with_continuous_outer", column & (z < 16)),
        ("outer_metal_with_one_voxel_gap", column & (z != 18)),
        ("metal_through_entire_film", column),
    ):
        mask = path.copy()
        mask.flat[options[:METAL_VOXELS - path.sum()]] = True
        assert mask.sum() == METAL_VOXELS and not np.any(mask & nitride)
        yield name, mask


def connected(mask):
    ids, _ = label(mask)
    return bool(np.any(np.intersect1d(ids[0], ids[-1]) > 0))


def verify():
    field = np.ones((8, 4, 4))
    field[:, 0, 0] = 100
    assert np.isclose(conductivity(field, 0), field.mean(), rtol=1e-10)
    field.fill(1)
    field[:6] = 100
    assert np.isclose(conductivity(field, 0), 8/(6/100+2), rtol=1e-10)


def main():
    verify()
    baseline_bytes = (SOURCE/"summary.json").read_bytes()
    baseline = json.loads(baseline_bytes)
    mesh_bytes = MESH.read_bytes()
    mesh = json.loads(mesh_bytes)
    assert mesh["source_transport_sha256"] == sha(baseline_bytes)
    path = SOURCE / f"{GEOMETRY}.npz"
    source_sha = sha(path.read_bytes())
    assert source_sha == mesh["comparison"][GEOMETRY]["voxels_sha256"]
    with np.load(path, allow_pickle=False) as encoded:
        inner = encoded["phase_index_zyx"].astype(bool)
    assert inner.shape == (16, 16, 16) and inner.mean() == .125
    labels = np.concatenate((inner, np.full((4,*inner.shape[1:]), 2,dtype=np.uint8)))
    nitride = labels == 1
    assert connected(nitride[:16]) and not connected(nitride)
    thickness_cm = (baseline["inner_nm"]+baseline["outer_nm"])*1e-7
    allowable_leakage = baseline["current_mA_cm2"]*1e-3*LEAKAGE_FRACTION
    max_sigma = allowable_leakage*thickness_cm/ELECTRONIC_BIAS_V
    witnesses=[]
    for witness in reaction_evidence():
        if witness["products"].get("Ag",0) > 0 and witness["reaction_energy_eV"] < 0:
            assert witness["source_sha256"] == sha((ROOT/witness["source"]).read_bytes())
            witnesses.append(witness)
    assert {w["formula"] for w in witnesses} == {"AgF","Ag2S"}
    OUT.mkdir(exist_ok=True)
    results = {}
    scenarios = {"no_metal": np.zeros_like(nitride), **dict(metal_scenarios(nitride))}
    for name, mask in scenarios.items():
        model = np.where(mask,3,labels)
        through = connected(mask)
        assert through == (name=="metal_through_entire_film")
        file = OUT / f"{name}.npz"
        np.savez_compressed(file, phase_index_zyx=model)
        rows = []
        for n in NITRIDE_CONTRASTS:
            for outer in OUTER_CONTRASTS:
                sequence = []
                for metal in CONTRASTS if mask.any() else (1.,):
                    field = np.array([1.,n,outer,metal])[model]
                    factor = conductivity(field,0)
                    lower = 1/np.mean(1/field)
                    assert lower*(1-1e-7) <= factor <= field.mean()*(1+1e-7)
                    if through:
                        assert factor >= metal/(mask.shape[1]*mask.shape[2])*(1-1e-7)
                    sequence.append(factor)
                    rows.append(dict(beta_to_matrix_electronic_contrast=n,
                                     outer_to_matrix_electronic_contrast=outer,
                                     metal_to_matrix_electronic_contrast=metal,
                                     film_to_matrix_electronic_conductivity=factor,
                                     max_matrix_sigma_S_cm_for_assumed_budget=max_sigma/factor))
                assert all(a <= b*(1+1e-7) for a,b in zip(sequence, sequence[1:]))
        results[name] = dict(metal_volume_fraction=float(mask.mean()), metal_spans_full_film=through,
                              metal_spans_inner_layer=connected(mask[:16]), voxels_sha256=sha(file.read_bytes()),
                              contrasts=rows)
    for record in results.values():
        for row in record["contrasts"]:
            n,outer = (row[k] for k in ("beta_to_matrix_electronic_contrast",
                                        "outer_to_matrix_electronic_contrast"))
            reference = next(v["film_to_matrix_electronic_conductivity"] for v in results["no_metal"]["contrasts"]
                             if v["beta_to_matrix_electronic_contrast"]==n and v["outer_to_matrix_electronic_contrast"]==outer)
            row["leakage_factor_vs_no_metal"] = row["film_to_matrix_electronic_conductivity"]/reference
    outer_sufficient = allowable_leakage*baseline["outer_nm"]*1e-7/ELECTRONIC_BIAS_V
    full_channel_fraction = 1/(inner.shape[1]*inner.shape[2])
    # Replacing the entire inner region with a perfect conductor bounds
    # current above when all paths still cross the continuous outer layer.
    maximum_film_to_outer = (baseline["inner_nm"]+baseline["outer_nm"])/baseline["outer_nm"]
    for name in ("no_metal","dispersed_islands","through_metal_with_continuous_outer"):
        for row in results[name]["contrasts"]:
            assert (row["film_to_matrix_electronic_conductivity"]
                    <= maximum_film_to_outer*row["outer_to_matrix_electronic_contrast"]*(1+1e-7))
    report = dict(geometry=GEOMETRY, source_voxel_sha256=source_sha, transport_summary_sha256=sha(baseline_bytes),
                  refined_transport_summary_sha256=sha(mesh_bytes), ag_conversion_witnesses=witnesses,
                  phase_labels={"LiF":0,"beta_Li3N":1,"outer":2,"metal":3}, results=results,
                  assumed_electronic_bias_V=ELECTRONIC_BIAS_V, assumed_leakage_fraction=LEAKAGE_FRACTION,
                  max_effective_film_sigma_S_cm_for_assumed_budget=max_sigma,
                  sufficient_continuous_outer_electronic_sigma_ceiling_S_cm=outer_sufficient,
                  through_metal_column_area_fraction=full_channel_fraction,
                  necessary_through_column_metal_sigma_ceiling_S_cm=max_sigma/full_channel_fraction,
                  absolute_electronic_conductivity_admitted=False, joint_ion_electron_performance_admitted=False,
                  scope="Conditional linear electronic transport in defined metal-residue geometries at 5 nm "
                        "resolution, ideal electronic contacts and no tunnelling. Electronic conductivities are "
                        "unknown. Ratios and the test budget are illustrative, rather than derived from DFT gaps. "
                        "Ag reaction energies establish a possible metal product, not its fraction or geometry.")
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    for name, form in results.items():
        representative = next(v for v in reversed(form["contrasts"])
                              if v["beta_to_matrix_electronic_contrast"]==1 and v["outer_to_matrix_electronic_contrast"]==1)
        print(name, form["metal_spans_full_film"], representative["leakage_factor_vs_no_metal"])


if __name__=="__main__":
    main()
