"""Homogenize linear elasticity on periodic three-dimensional SEI voxels."""
import itertools
import json
import sqlite3
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

from optimize_sei_composites import ROOT, laminate, stiffness


def element_operators():
    """Unit trilinear brick, 2x2x2 Gauss quadrature, Voigt x/y/z/yz/xz/xy."""
    corners = np.array(list(itertools.product((0, 1), repeat=3)))
    signs = 2*corners-1
    gauss = (1-1/np.sqrt(3))/2, (1+1/np.sqrt(3))/2
    operators = []
    for point in itertools.product(gauss, repeat=3):
        factors = np.where(corners, point, 1-np.array(point))
        dx, dy, dz = (signs[:, i]*np.prod(np.delete(factors, i, axis=1), axis=1)
                      for i in range(3))
        b = np.zeros((6, 24))
        b[0, 0::3], b[1, 1::3], b[2, 2::3] = dx, dy, dz
        b[3, 1::3], b[3, 2::3] = dz, dy
        b[4, 0::3], b[4, 2::3] = dz, dx
        b[5, 0::3], b[5, 1::3] = dy, dx
        operators.append(b)
    return corners, np.array(operators)


def homogenize(labels, tensors, *, macroscopic_stress=None):
    corners, b = element_operators()
    n = labels.shape
    voxel_count = labels.size
    zyx = np.indices(n).reshape(3, -1).T
    nodes = (zyx[:, None, :] + corners[None, :, ::-1]) % n
    nodes = np.ravel_multi_index(nodes.transpose(2, 0, 1), n)
    dofs = (3*nodes[:, :, None]+np.arange(3)).reshape(voxel_count, 24)
    flat = labels.ravel()
    element_k = np.einsum("gmi,pmn,gnj->pij", b, tensors, b)/8
    mean_b = b.mean(axis=0)
    affine_load = np.einsum("mi,pmn->pin", mean_b, tensors)
    voxel_k = element_k[flat].ravel()
    rows = np.broadcast_to(dofs[:, :, None], (voxel_count, 24, 24)).ravel()
    cols = np.broadcast_to(dofs[:, None, :], (voxel_count, 24, 24)).ravel()
    ndof = 3*voxel_count
    k = coo_matrix((voxel_k, (rows, cols)), shape=(ndof, ndof)).tocsr()[3:, 3:]
    preconditioner = diags(1/k.diagonal()).tocsr()
    rhs = np.zeros((ndof, 6))
    np.add.at(rhs, dofs, affine_load[flat])
    relaxed = np.zeros((ndof, 6))
    for j in range(6):
        f = rhs[3:, j]
        if np.linalg.norm(f) < 1e-10:
            continue
        relaxed[3:, j], status = cg(k, f, M=preconditioner, rtol=1e-10, maxiter=4000)
        if status or np.linalg.norm(k@relaxed[3:, j]-f) > 2e-10*np.linalg.norm(f):
            raise RuntimeError(f"Periodic elasticity solve failed for mode {j}")
    # The quadratic energy after elimination of periodic displacement fluctuations.
    effective = tensors[flat].mean(axis=0)-rhs.T@relaxed/voxel_count
    if np.max(abs(effective-effective.T)) > 1e-7:
        raise RuntimeError("Elastic reciprocity check failed")
    effective = (effective+effective.T)/2
    if np.linalg.eigvalsh(effective).min() <= 0:
        raise RuntimeError("Elastic tensor is not positive definite")
    if macroscopic_stress is not None:
        macro_stress = np.asarray(macroscopic_stress, dtype=float)
        if macro_stress.shape != (6,) or not np.isfinite(macro_stress).all():
            raise ValueError("Expected a finite six-component macroscopic stress")
        macro_strain = np.linalg.solve(effective, macro_stress)
        displacements = -(relaxed @ macro_strain)[dofs]
        strain = macro_strain + np.einsum("gmi,vi->vgm", b, displacements)
        stress = np.einsum("vmn,vgn->vgm", tensors[flat], strain)
        strain_energy = np.einsum("vgm,vgm->vg", strain, stress).mean()
        if (not np.allclose(stress.mean(axis=(0, 1)), macro_stress, atol=1e-8, rtol=0)
            or not np.isclose(strain_energy, macro_strain@macro_stress, atol=1e-9, rtol=1e-8)):
            raise RuntimeError("Microscopic stress or energy does not reproduce homogenized response")
        return effective, stress
    return effective


def main():
    source = ROOT/"results/composite_design_3d_v1"
    summary = json.loads((source/"summary.json").read_bytes())
    phase_ids = summary["architectures"][0]["phase_ids"]
    phase_evidence = summary["metadata"]["phase_evidence"]
    tensors = np.array([stiffness(phase_evidence[p]["B_GPa"], phase_evidence[p]["G_GPa"])
                        for p in phase_ids])
    assert np.allclose(homogenize(np.zeros((4, 4, 4), dtype=int), tensors), tensors[0])
    results = []
    for architecture in summary["architectures"]:
        with np.load(source/architecture["voxel_file"], allow_pickle=False) as encoded:
            labels = encoded["phase_index_zyx"]
            assert list(encoded["phase_ids"]) == phase_ids and labels.shape == tuple(architecture["grid_zyx"])
        fraction = np.bincount(labels.ravel(), minlength=2)/labels.size
        assert np.allclose(fraction, architecture["volume_fractions"])
        effective = homogenize(labels, tensors)
        voigt = np.einsum("i,ijk->jk", fraction, tensors)
        reuss = np.linalg.inv(np.einsum("i,ijk->jk", fraction, np.linalg.inv(tensors)))
        assert np.linalg.eigvalsh(voigt-effective).min() > -1e-7
        assert np.linalg.eigvalsh(effective-reuss).min() > -1e-7
        if architecture["id"] == "layers":
            assert np.allclose(effective, laminate(tensors, fraction), atol=1e-7)
        s = np.linalg.inv(effective)
        row = dict(id=architecture["id"], phase_ids=phase_ids, fractions=fraction.tolist(),
                   Cij_GPa=effective.tolist(), E_xyz_GPa=(1/np.diag(s)[:3]).tolist(),
                   G_yz_xz_xy_GPa=(1/np.diag(s)[3:]).tolist(), voxel_file=architecture["voxel_file"],
                   sigma_li_S_cm=architecture["sigma_li_S_cm"], fracture_toughness=None)
        results.append(row)
        print(row["id"], np.round(row["E_xyz_GPa"], 4))
    out = ROOT/"results/composite_3d_elastic_v1"
    out.mkdir(exist_ok=True)
    report = dict(method="periodic trilinear brick FEM, small strain, bonded isotropized phases",
                  source="results/composite_design_3d_v1/summary.json", phase_evidence=phase_evidence,
                  voigt_order=["xx", "yy", "zz", "yz", "xz", "xy"],
                  verification=["homogeneous", "Backus layered solution", "tensor Voigt/Reuss bounds",
                                "six residuals per heterogeneous cell", "positive stiffness"],
                  architectures=results)
    (out/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    with sqlite3.connect(out/"elasticity.sqlite") as db:
        db.execute("CREATE TABLE IF NOT EXISTS composite_elastic (id TEXT PRIMARY KEY,result_json TEXT NOT NULL)")
        db.execute("DELETE FROM composite_elastic")
        db.executemany("INSERT INTO composite_elastic VALUES (?,?)",[(r["id"],json.dumps(r)) for r in results])
        assert db.execute("pragma integrity_check").fetchone()==("ok",)


if __name__ == "__main__":
    main()
