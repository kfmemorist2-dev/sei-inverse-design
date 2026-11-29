"""Compare 3D SEI geometries at fixed composition with a voxel resistor network."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np
from scipy.ndimage import label
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

from optimize_sei_composites import ROOT, available, mixed_moduli, young


def conductivity(field, axis, *, phase=None, interface_asr=0.0, voxel_cm=None,
                 terminal_asr=None, return_flux=False, interface_pairs_asr=None, linear_solver=spsolve):
    """Finite volumes on cubic cells, with optional ASR at unlike voxel faces.

    With interfacial resistance enabled, field is in S/cm and interface_asr
    is expressed per local interface area in ohm cm². Optional terminal ASR
    maps use the transverse array order after moving the driving axis first.
    Alternatively, interface_pairs_asr assigns ASR to unordered pairs of labels.
    A field with three trailing components gives diagonal conductivity along
    the three spatial array axes, in the same order as those axes.
    A custom linear solver must return the node voltages; flux balance is
    checked independently here.
    """
    field = np.asarray(field)
    directional = field.ndim == 4 and field.shape[-1] == 3
    if field.ndim != 3 and not directional:
        raise ValueError("Expected a cubic-cell scalar field or three diagonal components")
    if axis not in (-3, -2, -1, 0, 1, 2):
        raise ValueError("Driving axis must be a spatial array axis")
    axis %= 3
    if directional and (not np.isfinite(field).all() or (field <= 0).any()):
        raise ValueError("Diagonal conductivity components must be positive and finite")
    spatial = field.shape[:3]
    if not np.isfinite(interface_asr) or interface_asr < 0:
        raise ValueError("Interface ASR must be finite and nonnegative")
    pairs = interface_pairs_asr or {}
    if pairs and interface_asr:
        raise ValueError("Use either a common or pair-specific internal ASR")
    if any(a >= b or not np.isfinite(r) or r < 0 for (a, b), r in pairs.items()):
        raise ValueError("Interface pairs must have ascending distinct labels and nonnegative finite ASR")
    if (interface_asr or pairs or terminal_asr is not None) and (
            not voxel_cm or not np.isfinite(voxel_cm) or voxel_cm <= 0):
        raise ValueError("ASR requires positive voxel spacing")
    if interface_asr or pairs:
        if phase is None or phase.shape != spatial:
            raise ValueError("Internal interface ASR requires phase labels")
        phase = np.moveaxis(phase, axis, 0)
    field = np.moveaxis(field, axis, 0)
    aligned = field.shape[:3]
    indices = np.arange(np.prod(aligned)).reshape(aligned)
    driving_axis = axis
    axis_order = [driving_axis, *(dim for dim in range(3) if dim != driving_axis)]
    rows, cols, weights = [], [], []
    for dim in range(3):
        lo = [slice(None)] * 3
        hi = lo.copy()
        lo[dim], hi[dim] = slice(None, -1), slice(1, None)
        lo, hi = tuple(lo), tuple(hi)
        a, b = indices[lo].ravel(), indices[hi].ravel()
        normal_field = field[..., axis_order[dim]] if directional else field
        resistance = (1/normal_field[lo]+1/normal_field[hi])/2
        if interface_asr:
            resistance += (interface_asr/voxel_cm)*(phase[lo]!=phase[hi])
        for (p, q), asr in pairs.items():
            pair = ((phase[lo] == p) & (phase[hi] == q)) | ((phase[lo] == q) & (phase[hi] == p))
            resistance += (asr/voxel_cm)*pair
        g = (1/resistance).ravel()
        rows.extend((a, b, a, b))
        cols.extend((a, b, b, a))
        weights.extend((g, g, -g, -g))
    shape = (indices.size, indices.size)
    laplacian = coo_matrix((np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
                           shape=shape).tocsr()
    boundary = np.zeros(indices.size)
    rhs = np.zeros(indices.size)
    left = indices[0].ravel()
    right = indices[-1].ravel()
    def terminal_conductance(face, asr):
        values = np.broadcast_to(np.asarray(asr, dtype=float), face.shape)
        if np.isnan(values).any() or (values < 0).any():
            raise ValueError("Terminal ASR must be nonnegative")
        return (1/(0.5/face+values/voxel_cm)).ravel()

    normal_field = field[..., driving_axis] if directional else field
    if terminal_asr is None:
        left_g, right_g = 2*normal_field[0].ravel(), 2*normal_field[-1].ravel()
    else:
        left_g = terminal_conductance(normal_field[0], terminal_asr[0])
        right_g = terminal_conductance(normal_field[-1], terminal_asr[1])
        if not left_g.any() or not right_g.any():
            raise ValueError("Each terminal needs at least one open face")
    boundary[left] += left_g
    boundary[right] += right_g
    rhs[left] = left_g
    voltage = linear_solver(laplacian + diags(boundary), rhs)
    inlet_flux = left_g*(1-voltage[left])
    outlet_flux = right_g*voltage[right]
    inlet, outlet = inlet_flux.sum(), outlet_flux.sum()
    if not np.isclose(inlet, outlet, rtol=1e-8, atol=1e-20):
        raise RuntimeError("Current balance failed")
    effective = float(inlet*aligned[0]/left.size)
    if return_flux:
        shape = aligned[1:]
        return effective, inlet_flux.reshape(shape), outlet_flux.reshape(shape)
    return effective


def geometry(n, seed):
    n8 = n//8
    z, y, x = np.indices((n, n, n))
    # Label 1 occupies exactly one eighth of the cube in every topology.
    layers = z < n8
    columns = (x % (n//2) < n//4) & (y % (n//2) < n//8)
    grains = ((z % (n//2) >= n8) & (z % (n//2) < 3*n8)
              & (y % (n//2) >= n8) & (y % (n//2) < 3*n8)
              & (x % (n//2) >= n8) & (x % (n//2) < 3*n8))
    # A full surface layer plus columns with a smaller footprint.
    hybrid = z < n8//2
    remaining = layers.sum() - hybrid.sum()
    ranking = np.lexsort((z.ravel(), ((x-n//2)**2+(y-n//2)**2).ravel()))
    options = ranking[~hybrid.ravel()[ranking]]
    hybrid.ravel()[options[:remaining]] = True
    random = np.zeros(n**3, dtype=bool)
    random[np.random.default_rng(seed).choice(n**3, int(layers.sum()), replace=False)] = True
    return dict(layers=layers, columns=columns, dispersed_grains=grains,
                surface_layer_and_columns=hybrid, random=random.reshape(layers.shape))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", type=Path, default=ROOT/"results/composite_design_v1/candidates.sqlite")
    parser.add_argument("--output", type=Path, default=ROOT/"results/composite_design_3d_v1")
    parser.add_argument("--inputs", type=Path, default=ROOT/"config/composite_design_inputs_v1.json")
    parser.add_argument("--phase-ids", nargs=2, default=["COD:9008667", "COD:9009060"])
    parser.add_argument("--n", type=int, default=16)
    parser.add_argument("--thickness-nm", type=float, default=100)
    parser.add_argument("--temperature-K", type=float, default=298.15)
    parser.add_argument("--seed", type=int, default=20261118)
    args = parser.parse_args()
    if args.n < 16 or args.n % 16 or args.n > 48:
        parser.error("Use a grid size of 16, 32 or 48")
    if len(set(args.phase_ids)) != 2 or not np.isfinite(args.thickness_nm) or args.thickness_nm <= 0:
        parser.error("Provide two distinct phases and a positive finite thickness")
    with sqlite3.connect(args.database.resolve().as_uri()+"?mode=ro", uri=True) as db:
        phases = {key: json.loads(value) for key, value in db.execute("SELECT id,evidence_json FROM phase")}
    inputs = json.loads(args.inputs.read_bytes())
    a, b = [phases[p] for p in args.phase_ids]
    k, g = [np.array([a[key], b[key]]) for key in ("B_GPa","G_GPa")]
    f = np.array([.875,.125])
    v, r = mixed_moduli(k,g,f)
    actual = {key: available(inputs.get("materials", {}), args.phase_ids, key, args.temperature_K)
              for key in ("sigma_li_S_cm", "sigma_e_S_cm")}
    args.output.mkdir(parents=True, exist_ok=True)
    records = []
    for name, mask in geometry(args.n,args.seed).items():
        if not np.isclose(mask.mean(),f[1]):
            raise ValueError(f"Composition differs: {name}")
        ids, count = label(mask)
        spanning = (np.intersect1d(ids[0],ids[-1]) > 0).any()
        # Synthetic phase contrast isolates geometric effects at fixed composition.
        normalized = {key: conductivity(np.where(mask,100.,1.), axis)
                      for axis,key in enumerate(("z","y","x"))}
        physical = {}
        for key, values in actual.items():
            if values is None:
                physical[key] = None
                continue
            physical[key] = {direction: conductivity(values[mask.astype(int)],axis)
                             for axis,direction in enumerate(("z","y","x"))}
        path = args.output/(name+".npz")
        np.savez_compressed(path, phase_index_zyx=mask.astype(np.uint8),
                            phase_ids=args.phase_ids, voxel_nm=args.thickness_nm/args.n)
        n = args.n
        spacing = args.thickness_nm/n
        vtk = (
            f"# vtk DataFile Version 3.0\nSEI {name}, phase 0 {a['formula']}, phase 1 {b['formula']}\n"
            f"ASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS {n+1} {n+1} {n+1}\nORIGIN 0 0 0\n"
            f"SPACING {spacing} {spacing} {spacing}\nCELL_DATA {mask.size}\n"
            "SCALARS phase_id unsigned_char 1\nLOOKUP_TABLE default\n"
        )
        data = "\n".join(" ".join(str(int(value)) for value in line) for line in mask.reshape(-1, n))
        path.with_suffix(".vtk").write_text(vtk+data+"\n", encoding="ascii")
        row = dict(id=name, phase_ids=args.phase_ids, volume_fractions=f.tolist(),
                   grid_zyx=list(mask.shape), voxel_file=path.name,
                   phase_1_components=count, phase_1_percolates_z=bool(spanning),
                   phase_1_contact_fraction_li_z0=float(mask[0].mean()),
                   phase_1_contact_fraction_electrolyte_zmax=float(mask[-1].mean()),
                   E_voigt_GPa=young(*v), E_reuss_GPa=young(*r),
                   normalized_transport_demo=normalized, **physical)
        if physical["sigma_li_S_cm"]:
            row["bulk_only_z_ASR_ohm_cm2"] = args.thickness_nm*1e-7/physical["sigma_li_S_cm"]["z"]
        records.append(row)
    metadata = dict(model="3d finite-volume resistor network", axis_order="z,y,x", z0="Li side",
                    thickness_nm=args.thickness_nm, temperature_K=args.temperature_K, seed=args.seed,
                    phase_evidence={key: phases[key] for key in args.phase_ids},
                    transport_input_evidence=inputs.get("materials", {}),
                    source_candidates_sha256=hashlib.sha256(args.database.read_bytes()).hexdigest(),
                    demo_phase_conductivity=[1,100], demo_units="dimensionless",
                    lateral_boundaries="blocking", internal_contact_resistance="not modeled",
                    mechanical_scope="composition-only linear-elastic bounds")
    report = dict(metadata=metadata, architectures=records)
    with sqlite3.connect(args.output/"structures.sqlite") as db:
        db.execute("CREATE TABLE IF NOT EXISTS morphology(id TEXT PRIMARY KEY, result_json TEXT NOT NULL)")
        db.execute("CREATE TABLE IF NOT EXISTS metadata(model_json TEXT NOT NULL)")
        db.execute("DELETE FROM morphology")
        db.execute("DELETE FROM metadata")
        db.executemany("INSERT INTO morphology VALUES (?,?)",[(row["id"],json.dumps(row)) for row in records])
        db.execute("INSERT INTO metadata VALUES (?)",(json.dumps(metadata),))
    (args.output/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    for row in records:
        print(row["id"],row["phase_1_percolates_z"],row["normalized_transport_demo"]["z"])


if __name__ == "__main__":
    main()
