"""Compare anisotropic bonded elastic response for equal-composition SEI geometries."""
import hashlib
import json
import sqlite3
import zipfile

import numpy as np

from audit_beta_nitride_native_GPU import replay as replay_beta
from homogenize_sei_voxels import ROOT, homogenize, laminate


SOURCE = ROOT / "results/sei_three_phase_transport_v6"
OUT = ROOT / "results/sei_bridge_mechanics_v7"
PHASE_DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
BETA_AUDIT = ROOT / "results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json"
LIF_CALC = "DFT:LiF:original_native:b20db892444c8dcf"
NORMAL_LOAD = [0., 0., -1., 0., 0., 0.]
NAMES = ("layers", "columns", "two_axis_bridge_wide_contacts",
         "two_axis_bridge_2_lower_fraction_comparison")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tensors_and_evidence():
    query = """SELECT o.value_json, c.source_audit_path, c.source_audit_sha256, o.unit
               FROM calculation_record c JOIN property_observation o ON c.id=o.calculation_id
               WHERE c.id=? AND o.quantity='Cij' AND c.single_phase_id='COD:9008667'"""
    with sqlite3.connect(PHASE_DB.resolve().as_uri() + "?mode=ro", uri=True) as db:
        lif, path, digest, unit = db.execute(query, (LIF_CALC,)).fetchone()
    assert unit == "GPa" and sha(ROOT / path) == digest
    audit, beta = replay_beta()
    retained = json.loads(BETA_AUDIT.read_bytes())
    assert json.loads(json.dumps(audit)) == retained and audit["raw_native_tensor_audit_passed"]
    beta_archive = ROOT / "results/server_bundles" / audit["source_archive"]["file"]
    with zipfile.ZipFile(beta_archive) as raw:
        member = "campaigns/polymorph_relax_continuation_v1/beta_Li3N_ideal/job_194841/relax2/CONTCAR"
        c_axis = np.fromstring(raw.read(member).decode().splitlines()[4], sep=" ")
    assert np.allclose(c_axis[:2], 0, atol=1e-8) and c_axis[2] > 0
    matrices = np.array([json.loads(lif), beta])
    assert np.allclose(matrices, matrices.transpose(0, 2, 1), atol=1e-7, rtol=0)
    assert np.linalg.eigvalsh(matrices).min() > 0
    return matrices, dict(LiF=dict(calculation=LIF_CALC, raw_audit=path, raw_audit_sha256=digest),
                          beta_Li3N=dict(raw_audit=BETA_AUDIT.relative_to(ROOT).as_posix(),
                                         raw_audit_sha256=sha(BETA_AUDIT), model=audit["structure_scope"],
                                         source_c_axis_cartesian_A=c_axis.tolist()))


def von_mises(stress):
    xx, yy, zz, yz, xz, xy = np.moveaxis(stress, -1, 0)
    return np.sqrt(((xx-yy)**2 + (yy-zz)**2 + (zz-xx)**2)/2 + 3*(yz**2 + xz**2 + xy**2))


def rotate_stiffness(stiffness, basis):
    pairs = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    result = np.empty_like(stiffness)
    for column, (i, j) in enumerate(pairs):
        strain = np.zeros((3, 3))
        strain[i, j] = strain[j, i] = 1 if i == j else .5
        original = basis @ strain @ basis.T
        strain_vec = np.array([original[a, b] * (1 if a == b else 2) for a, b in pairs])
        stress = np.zeros((3, 3))
        for (a, b), value in zip(pairs, stiffness @ strain_vec):
            stress[a, b] = stress[b, a] = value
        rotated = basis.T @ stress @ basis
        result[:, column] = [rotated[a, b] for a, b in pairs]
    assert np.allclose(result, result.T, atol=1e-8) and np.linalg.eigvalsh(result).min() > 0
    return result


def compare(name, labels, tensors):
    effective, stress = homogenize(labels, tensors, macroscopic_stress=NORMAL_LOAD)
    fraction = np.bincount(labels.ravel(), minlength=2) / labels.size
    voigt = np.einsum("p,pij->ij", fraction, tensors)
    reuss = np.linalg.inv(np.einsum("p,pij->ij", fraction, np.linalg.inv(tensors)))
    assert min(np.linalg.eigvalsh(voigt-effective).min(), np.linalg.eigvalsh(effective-reuss).min()) > -1e-7
    if name == "layers":
        assert np.allclose(effective, laminate(tensors, fraction), atol=1e-7, rtol=0)
    diagonal = np.diag(np.linalg.inv(effective))
    local = von_mises(stress)
    phase_statistics = {}
    for phase, label in enumerate(("LiF", "beta_Li3N")):
        values = local[labels.ravel() == phase]
        phase_statistics[label] = dict(mean=float(values.mean()), p95=float(np.quantile(values, .95)),
                                       peak=float(values.max()))
    return dict(Cij_GPa=effective.tolist(), E_xyz_GPa=(1/diagonal[:3]).tolist(),
                G_yz_xz_xy_GPa=(1/diagonal[3:]).tolist(), phase_von_Mises_ratio=phase_statistics)


def main():
    matrices, evidence = tensors_and_evidence()
    # The three normal components rotate x->z, y->x, z->y; cyclic permutation
    # is a proper rotation and preserves the engineering-shear convention.
    permutation = [1, 2, 0, 4, 5, 3]
    beta_in_plane = matrices[1][np.ix_(permutation, permutation)]
    normal = np.ones(3)/np.sqrt(3)
    x_axis = np.array([1., -1., 0.])/np.sqrt(2)
    basis = np.column_stack((x_axis, np.cross(normal, x_axis), normal))
    assert np.allclose(basis.T @ basis, np.eye(3)) and np.isclose(np.linalg.det(basis), 1)
    lif_111 = rotate_stiffness(matrices[0], basis)
    uniaxial = np.full(6, 1/3)
    assert np.isclose(np.linalg.inv(lif_111)[2, 2], uniaxial@np.linalg.solve(matrices[0], uniaxial))
    rotations = {
        "LiF_001_beta_c_out_of_plane": matrices,
        "LiF_001_beta_c_in_plane": np.array([matrices[0], beta_in_plane]),
        "LiF_111_beta_c_out_of_plane": np.array([lif_111, matrices[1]]),
        "LiF_111_beta_c_in_plane": np.array([lif_111, beta_in_plane]),
    }
    for phase in (0, 1):
        homogeneous = np.full((4, 4, 4), phase, dtype=int)
        c, s = homogenize(homogeneous, matrices, macroscopic_stress=NORMAL_LOAD)
        assert np.allclose(c, matrices[phase]) and np.allclose(s, NORMAL_LOAD)
        assert np.allclose(von_mises(s), 1)
    summary = SOURCE / "summary.json"
    transport = json.loads(summary.read_bytes())
    target_path = ROOT / "config/sei_inverse_targets_v1.json"
    target = json.loads(target_path.read_bytes())
    OUT.mkdir(exist_ok=True)
    results = []
    for name in NAMES:
        path = SOURCE / f"{name}.npz"
        with np.load(path, allow_pickle=False) as voxels:
            labels = voxels["phase_index_zyx"]
        source = transport["results"][name]
        assert labels.shape == (16, 16, 16) and labels.mean() == source["inner_nitride_fraction"]
        elastic = {orientation: compare(name, labels, tensors) for orientation, tensors in rotations.items()}
        blocked = next(row for row in source["scenarios"]
                       if row["scenario"] == "both_boundaries" and row["blocked_li_contact"])
        results.append(dict(geometry=name, voxels_sha256=sha(path), nitride_fraction=float(labels.mean()),
                            mechanics=elastic, transport_matched_voxels=blocked))
        print(name, {k: [round(v["E_xyz_GPa"][2], 3), round(v["phase_von_Mises_ratio"]["LiF"]["p95"], 3)]
                     for k, v in elastic.items()})
    report = dict(transport_summary_sha256=sha(summary), phase_evidence=evidence, phase_Cij_GPa=matrices.tolist(),
                  target_sha256=sha(target_path), illustrative_inner_min_Ez_GPa=target["inner_min_GPa"],
                  LiF_directions="Normals in the Cartesian frame of the actual cubic DFT tensor",
                  macroscopic_stress_GPa=NORMAL_LOAD, Cij_order=["xx", "yy", "zz", "yz", "xz", "xy"],
                  verification=["homogeneous stress", "elastic energy", "average stress", "anisotropic laminate",
                                "tensor bounds", "positive stiffness", "converged periodic solves"],
                  scope="Periodic, perfectly bonded, linear elastic inner layer. Each phase is assigned an ideal uniform "
                        "texture. Unit compressive stress normalizes local concentrations. "
                        "Outer-layer mechanics, yield, fracture and electrochemical coupling are unverified.",
                  results=results)
    (OUT / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
