"""Independently assemble the periodic anisotropic voxel FEM with scikit-fem."""

import json

import numpy as np
import skfem
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from skfem import Basis, BilinearForm, ElementHex1, ElementVector, LinearForm, MeshHex, asm
from skfem.helpers import sym_grad

from homogenize_sei_voxels import homogenize
from screen_partial_SEI_channel_blockage import OUT as BANK, SOURCE, sha
from screen_ternary_oxide_location import ROOT, orientation_cases

OUT = BANK / "elasticity_skfem_crosscheck.json"


def strain(u):
    e = sym_grad(u)
    return np.array([e[0, 0], e[1, 1], e[2, 2], 2*e[1, 2], 2*e[0, 2], 2*e[0, 1]])


@BilinearForm
def elastic(u, v, w):
    return np.einsum("i...,ij...,j...->...", strain(v), w.stiffness, strain(u))


@LinearForm
def affine(v, w):
    return np.einsum("i...,i...->...", strain(v), w.macroscopic_stress)


def solve(labels, tensors):
    nz, ny, nx = labels.shape
    mesh = MeshHex.init_tensor(np.arange(nx+1.), np.arange(ny+1.), np.arange(nz+1.))
    basis = Basis(mesh, ElementVector(ElementHex1()), intorder=2)
    if basis.dx.shape != (labels.size, 8) or not np.isclose(basis.dx.sum(), labels.size):
        raise ValueError("Expected eight quadrature points per unit voxel")
    x, y, z = mesh.p[:, mesh.t].mean(axis=1).astype(int)
    local = tensors[labels[z, y, x]]
    c = local.transpose(1, 2, 0)[..., None]
    k = asm(elastic, basis, stiffness=c)
    rhs = np.column_stack([asm(affine, basis, macroscopic_stress=c[:, j])
                           for j in range(6)])
    # Identify opposite faces, edges and corners by the equivalence class of
    # each mesh vertex. Retain all six independent macroscopic strain loads.
    xyz = np.rint(mesh.p).astype(int)
    wrapped = np.ravel_multi_index((xyz[2] % nz, xyz[1] % ny, xyz[0] % nx), labels.shape)
    dofs = basis.nodal_dofs
    aliases = 3*wrapped[None, :] + np.arange(3)[:, None]
    p = coo_matrix((np.ones(dofs.size), (dofs.ravel(), aliases.ravel())),
                   shape=(basis.N, 3*labels.size)).tocsr()[:, 3:]
    a = (p.T @ k @ p).tocsc()
    b = p.T @ rhs
    response = splu(a).solve(b)
    if not np.allclose(a @ response, b, rtol=1e-9, atol=1e-10):
        raise ValueError("Periodic fluctuation equilibrium failed")
    effective = local.mean(axis=0)-b.T @ response/labels.size
    if not np.allclose(effective, effective.T, atol=1e-8, rtol=0):
        raise ValueError("Effective tensor lacks reciprocity")
    return effective


def main():
    source = SOURCE / "comparison.json"
    ref = json.loads(source.read_bytes())
    arch = BANK / "comparison.json"
    table = json.loads(arch.read_bytes())
    bank = BANK / table["voxel_and_flux_archive"]
    assert sha(source) == table["source_model_sha256"] and sha(bank) == table["archive_sha256"]
    base = np.array([row["Cij_GPa"] for row in ref["phase_elastic_evidence"]])
    for row in ref["phase_elastic_evidence"]:
        assert sha(ROOT / row["source_audit_path"]) == row["source_audit_sha256"]
    assert np.allclose(solve(np.zeros((3, 3, 3), dtype=int), base), base[0], atol=1e-10, rtol=0)
    with np.load(bank, allow_pickle=False) as data:
        masks = data["phase_index_zyx"]
    textures = {"LiF_001": base, "LiF_111": orientation_cases(base)["LiF_111_beta_c_through"]}
    rows = []
    for texture, tensors in textures.items():
        for index, factor in ((0, 1), (127, 1), (255, 1), (0, 2)):
            mask = masks[index].repeat(factor, 0).repeat(factor, 1).repeat(factor, 2)
            analytical_assembly = homogenize(mask, tensors)
            separate_assembly = solve(mask, tensors)
            delta = np.abs(separate_assembly - analytical_assembly)
            if delta.max() > 1e-7:
                raise ValueError(f"Independent assembled tensor disagrees for {texture}, {index}, {mask.shape}")
            rows.append(dict(texture=texture, mask_index=index, grid_zyx=list(mask.shape),
                             maximum_Cij_difference_GPa=float(delta.max()),
                             E_z_GPa=float(1/np.linalg.inv(separate_assembly)[2, 2]),
                             scikit_fem_Cij_GPa=separate_assembly.tolist()))
    output = dict(scope="Independent mesh, basis, quadrature and stiffness assembly with the same linear "
                        "elasticity, bonded periodic voxel assumptions and input tensors. Physical damage, "
                        "electrical transport and material properties are not independently determined.",
                  dependency={"scikit-fem": skfem.__version__}, source_masks_sha256=sha(bank),
                  source_tensor_table_sha256=sha(source), uniform_tensor_control_passed=True, results=rows)
    OUT.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(len(rows), max(row["maximum_Cij_difference_GPa"] for row in rows))


if __name__ == "__main__":
    main()
