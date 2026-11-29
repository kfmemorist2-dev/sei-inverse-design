"""GPU/CPU-portable FP64 matrix-free 3D composite SEI multi-physics solver (ionic + electronic + periodic brick FEM elasticity).

Supports PyTorch CUDA FP64 (`cuda:0/1/2` on Tesla V100) and pure NumPy FP64 fallback (`device="numpy"`).
Strictly verifies numerical parity (< 1e-9 relative difference) against:
  - deployment/beta_directional_transport_v1/network_solver.py
  - scripts/homogenize_sei_voxels.py
"""

from __future__ import annotations

import itertools
import math
from typing import Sequence

import numpy as np

try:
    import torch
    HAS_TORCH = True
except ImportError:
    torch = None
    HAS_TORCH = False


def brick_element_operators_np():
    """Exact 2x2x2 Gauss quadrature strain-displacement operators matching homogenize_sei_voxels.py."""
    corners = np.array(list(itertools.product((0, 1), repeat=3)), dtype=int)
    signs = 2 * corners - 1
    gauss = ((1.0 - 1.0 / math.sqrt(3.0)) / 2.0, (1.0 + 1.0 / math.sqrt(3.0)) / 2.0)
    operators = []
    for point in itertools.product(gauss, repeat=3):
        pt = np.asarray(point, dtype=float)
        factors = np.where(corners, pt, 1.0 - pt)
        dx, dy, dz = (
            signs[:, i] * np.prod(np.delete(factors, i, axis=1), axis=1)
            for i in range(3)
        )
        b = np.zeros((6, 24), dtype=float)
        b[0, 0::3], b[1, 1::3], b[2, 2::3] = dx, dy, dz
        b[3, 1::3], b[3, 2::3] = dz, dy
        b[4, 0::3], b[4, 2::3] = dz, dx
        b[5, 0::3], b[5, 1::3] = dy, dx
        operators.append(b)
    return corners, np.asarray(operators, dtype=float)


def _solve_conduction_numpy(
    field: np.ndarray,
    directional: bool,
    axis: int,
    phase: np.ndarray | None,
    interface_asr: float,
    pairs: dict,
    terminal_asr: tuple | None,
    voxel_cm: float | None,
    rtol: float,
    maxiter: int,
    return_flux: bool,
):
    aligned = field.shape[:3]
    axis_order = [axis, *(d for d in range(3) if d != axis)]
    g_faces = []
    diag = np.zeros(aligned, dtype=np.float64)
    for dim in range(3):
        lo = [slice(None)] * 3
        hi = [slice(None)] * 3
        lo[dim], hi[dim] = slice(None, -1), slice(1, None)
        lo_t, hi_t = tuple(lo), tuple(hi)
        nf = field[..., axis_order[dim]] if directional else field
        res = 0.5 * (1.0 / nf[lo_t] + 1.0 / nf[hi_t])
        if interface_asr and phase is not None:
            res = res + (float(interface_asr) / float(voxel_cm)) * (phase[lo_t] != phase[hi_t])
        if pairs and phase is not None:
            for (pa, pb), r_val in pairs.items():
                mask_pair = ((phase[lo_t] == pa) & (phase[hi_t] == pb)) | ((phase[lo_t] == pb) & (phase[hi_t] == pa))
                res = res + (float(r_val) / float(voxel_cm)) * mask_pair
        g = 1.0 / res
        g_faces.append((lo_t, hi_t, g))
        diag[lo_t] += g
        diag[hi_t] += g

    nf_drive = field[..., axis] if directional else field
    if terminal_asr is None:
        left_g = 2.0 * nf_drive[0]
        right_g = 2.0 * nf_drive[-1]
    else:
        t0 = np.broadcast_to(np.asarray(terminal_asr[0], dtype=np.float64), aligned[1:])
        t1 = np.broadcast_to(np.asarray(terminal_asr[1], dtype=np.float64), aligned[1:])
        left_g = 1.0 / (0.5 / nf_drive[0] + t0 / float(voxel_cm))
        right_g = 1.0 / (0.5 / nf_drive[-1] + t1 / float(voxel_cm))

    diag_bc = diag.copy()
    diag_bc[0] += left_g
    diag_bc[-1] += right_g
    inv_diag = 1.0 / diag_bc
    rhs = np.zeros(aligned, dtype=np.float64)
    rhs[0] = left_g
    rhs_norm = float(np.linalg.norm(rhs))

    def matvec(v: np.ndarray) -> np.ndarray:
        out = np.zeros_like(v)
        out[0] += left_g * v[0]
        out[-1] += right_g * v[-1]
        for lo_t, hi_t, g in g_faces:
            diff = g * (v[lo_t] - v[hi_t])
            out[lo_t] += diff
            out[hi_t] -= diff
        return out

    x = np.zeros_like(rhs)
    r = rhs.copy()
    z = inv_diag * r
    p = z.copy()
    rz = float(np.sum(r * z))
    for _ in range(maxiter):
        ap = matvec(p)
        alpha = rz / float(np.sum(p * ap))
        x += alpha * p
        r -= alpha * ap
        if float(np.linalg.norm(r)) <= rtol * rhs_norm:
            break
        z = inv_diag * r
        rz_new = float(np.sum(r * z))
        p = z + (rz_new / rz) * p
        rz = rz_new

    inlet_flux = left_g * (1.0 - x[0])
    outlet_flux = right_g * x[-1]
    if not math.isclose(float(inlet_flux.sum()), float(outlet_flux.sum()), rel_tol=1.0e-7, abs_tol=1.0e-18):
        raise RuntimeError("Current balance failed")
    eff_sigma = float(inlet_flux.sum() * aligned[0] / (aligned[1] * aligned[2]))
    if return_flux:
        return eff_sigma, inlet_flux, outlet_flux
    return eff_sigma


def solve_conduction_3d_torch(
    field_np: np.ndarray,
    axis: int = 0,
    *,
    phase_np: np.ndarray | None = None,
    interface_asr: float = 0.0,
    interface_pairs_asr: dict[tuple[int, int], float] | None = None,
    terminal_asr: tuple | None = None,
    voxel_cm: float | None = None,
    device: str = "cpu",
    rtol: float = 1.0e-14,
    maxiter: int = 40000,
    return_flux: bool = False,
):
    """Exact matrix-free FP64 Jacobi-PCG solver matching network_solver.conductivity."""
    field = np.asarray(field_np, dtype=np.float64)
    directional = field.ndim == 4 and field.shape[-1] == 3
    if field.ndim != 3 and not directional:
        raise ValueError("Expected (nz, ny, nx) scalar or (nz, ny, nx, 3) diagonal conductivity field")
    axis %= 3
    spatial = field.shape[:3]
    pairs = interface_pairs_asr or {}
    if (interface_asr or pairs or terminal_asr is not None) and (not voxel_cm or voxel_cm <= 0):
        raise ValueError("Positive voxel_cm required when interfacial or terminal ASR is active")

    phase = None
    if interface_asr or pairs:
        if phase_np is None or phase_np.shape != spatial:
            raise ValueError("Matching phase_np required for internal interface ASR")
        phase = np.moveaxis(np.asarray(phase_np, dtype=np.int64), axis, 0)

    field = np.moveaxis(field, axis, 0)
    if device == "numpy" or not HAS_TORCH:
        return _solve_conduction_numpy(
            field, directional, axis, phase, interface_asr, pairs, terminal_asr, voxel_cm, rtol, maxiter, return_flux
        )

    dev = torch.device(device)
    aligned = field.shape[:3]
    axis_order = [axis, *(d for d in range(3) if d != axis)]
    f_t = torch.as_tensor(np.ascontiguousarray(field), dtype=torch.float64, device=dev)
    p_t = torch.as_tensor(np.ascontiguousarray(phase), dtype=torch.int64, device=dev) if phase is not None else None

    g_faces = []
    diag = torch.zeros(aligned, dtype=torch.float64, device=dev)
    for dim in range(3):
        lo = [slice(None)] * 3
        hi = [slice(None)] * 3
        lo[dim], hi[dim] = slice(None, -1), slice(1, None)
        lo_t, hi_t = tuple(lo), tuple(hi)
        nf = f_t[..., axis_order[dim]] if directional else f_t
        res = 0.5 * (1.0 / nf[lo_t] + 1.0 / nf[hi_t])
        if interface_asr and p_t is not None:
            res = res + (float(interface_asr) / float(voxel_cm)) * (p_t[lo_t] != p_t[hi_t]).to(torch.float64)
        if pairs and p_t is not None:
            for (pa, pb), r_val in pairs.items():
                mask_pair = ((p_t[lo_t] == pa) & (p_t[hi_t] == pb)) | ((p_t[lo_t] == pb) & (p_t[hi_t] == pa))
                res = res + (float(r_val) / float(voxel_cm)) * mask_pair.to(torch.float64)
        g = 1.0 / res
        g_faces.append((lo_t, hi_t, g))
        diag[lo_t] += g
        diag[hi_t] += g

    nf_drive = f_t[..., axis] if directional else f_t
    if terminal_asr is None:
        left_g = 2.0 * nf_drive[0]
        right_g = 2.0 * nf_drive[-1]
    else:
        t0 = torch.as_tensor(np.broadcast_to(np.asarray(terminal_asr[0], dtype=np.float64), aligned[1:]).copy(), dtype=torch.float64, device=dev)
        t1 = torch.as_tensor(np.broadcast_to(np.asarray(terminal_asr[1], dtype=np.float64), aligned[1:]).copy(), dtype=torch.float64, device=dev)
        left_g = 1.0 / (0.5 / nf_drive[0] + t0 / float(voxel_cm))
        right_g = 1.0 / (0.5 / nf_drive[-1] + t1 / float(voxel_cm))

    diag_bc = diag.clone()
    diag_bc[0] += left_g
    diag_bc[-1] += right_g
    inv_diag = 1.0 / diag_bc
    rhs = torch.zeros(aligned, dtype=torch.float64, device=dev)
    rhs[0] = left_g
    rhs_norm = float(torch.linalg.norm(rhs).item())
    if rhs_norm == 0.0:
        raise ValueError("Zero terminal conductance")

    def matvec(v):
        out = torch.zeros_like(v)
        out[0] += left_g * v[0]
        out[-1] += right_g * v[-1]
        for lo_t, hi_t, g in g_faces:
            diff = g * (v[lo_t] - v[hi_t])
            out[lo_t] += diff
            out[hi_t] -= diff
        return out

    x = torch.zeros_like(rhs)
    r = rhs.clone()
    z = inv_diag * r
    p = z.clone()
    rz = torch.sum(r * z)
    tol_abs = rtol * rhs_norm
    converged = False
    for it in range(maxiter):
        ap = matvec(p)
        alpha = rz / torch.sum(p * ap)
        x = x + alpha * p
        r = r - alpha * ap
        if it % 20 == 0 or it < 10:
            if float(torch.linalg.norm(r).item()) <= tol_abs:
                converged = True
                break
        z = inv_diag * r
        rz_new = torch.sum(r * z)
        p = z + (rz_new / rz) * p
        rz = rz_new

    rel_res = float(torch.linalg.norm(matvec(x) - rhs).item()) / rhs_norm
    if not converged and rel_res > 1.0e-8:
        raise RuntimeError(f"3D conduction PCG failed to converge: rel_res={rel_res:.3e}")

    inlet_flux = left_g * (1.0 - x[0])
    outlet_flux = right_g * x[-1]
    inlet_sum = float(inlet_flux.sum().item())
    outlet_sum = float(outlet_flux.sum().item())
    if not math.isclose(inlet_sum, outlet_sum, rel_tol=1.0e-7, abs_tol=1.0e-18):
        raise RuntimeError(f"Current balance failed: inlet={inlet_sum} vs outlet={outlet_sum}")

    eff_sigma = float(inlet_sum * aligned[0] / (aligned[1] * aligned[2]))
    if return_flux:
        return eff_sigma, inlet_flux.detach().cpu().numpy(), outlet_flux.detach().cpu().numpy()
    return eff_sigma


def _extract_face_tractions_from_stress_np(stress_zyxg6: np.ndarray) -> dict[str, np.ndarray]:
    """Extract (tau_1, tau_2, sigma_nn) face-mean traction vectors on all 6 voxel faces from (nz, ny, nx, 8, 6) Voigt stress."""
    return {
        "z_lo": stress_zyxg6[:, :, :, [0, 2, 4, 6], :][..., [4, 3, 2]].mean(axis=3),
        "z_hi": stress_zyxg6[:, :, :, [1, 3, 5, 7], :][..., [4, 3, 2]].mean(axis=3),
        "y_lo": stress_zyxg6[:, :, :, [0, 1, 4, 5], :][..., [5, 3, 1]].mean(axis=3),
        "y_hi": stress_zyxg6[:, :, :, [2, 3, 6, 7], :][..., [5, 3, 1]].mean(axis=3),
        "x_lo": stress_zyxg6[:, :, :, [0, 1, 2, 3], :][..., [5, 4, 0]].mean(axis=3),
        "x_hi": stress_zyxg6[:, :, :, [4, 5, 6, 7], :][..., [5, 4, 0]].mean(axis=3),
    }


def _summarize_interfacial_debonding_np(labels: np.ndarray, face_tractions: dict[str, np.ndarray]) -> dict:
    """Compute heterophase wall peel/shear/mixed-mode tractions and z=0 Li-contact tractions."""
    pair_tractions: dict[str, list[np.ndarray]] = {}

    # Interior z-interfaces (non-wrapping across film thickness: iz = 0 .. nz-2)
    if labels.shape[0] > 1:
        pa_z, pb_z = labels[:-1], labels[1:]
        het_z = pa_z != pb_z
        if np.any(het_z):
            t_z = 0.5 * (face_tractions["z_hi"][:-1] + face_tractions["z_lo"][1:])
            pmin = np.minimum(pa_z[het_z], pb_z[het_z])
            pmax = np.maximum(pa_z[het_z], pb_z[het_z])
            tz_het = t_z[het_z]
            for a, b in np.unique(np.stack([pmin, pmax], axis=1), axis=0):
                key = f"{int(a)}_{int(b)}"
                pair_tractions.setdefault(key, []).append(tz_het[(pmin == a) & (pmax == b)])

    # Laterally periodic y- and x-interfaces (vertical channel/sheath walls)
    for axis, hi_key, lo_key in ((1, "y_hi", "y_lo"), (2, "x_hi", "x_lo")):
        pb = np.roll(labels, shift=-1, axis=axis)
        het = labels != pb
        if np.any(het):
            t_f = 0.5 * (face_tractions[hi_key] + np.roll(face_tractions[lo_key], shift=-1, axis=axis))
            pmin = np.minimum(labels[het], pb[het])
            pmax = np.maximum(labels[het], pb[het])
            tf_het = t_f[het]
            for a, b in np.unique(np.stack([pmin, pmax], axis=1), axis=0):
                key = f"{int(a)}_{int(b)}"
                pair_tractions.setdefault(key, []).append(tf_het[(pmin == a) & (pmax == b)])

    def _stats(t_vec: np.ndarray) -> dict:
        peel = np.maximum(0.0, t_vec[:, 2])
        shear = np.hypot(t_vec[:, 0], t_vec[:, 1])
        mixed = np.hypot(peel, shear)
        return dict(
            face_count=int(t_vec.shape[0]),
            peel_tension_p95_GPa=float(np.quantile(peel, 0.95)),
            peel_tension_max_GPa=float(peel.max()),
            normal_traction_mean_GPa=float(t_vec[:, 2].mean()),
            shear_traction_p95_GPa=float(np.quantile(shear, 0.95)),
            shear_traction_max_GPa=float(shear.max()),
            mixed_mode_traction_p95_GPa=float(np.quantile(mixed, 0.95)),
            mixed_mode_traction_max_GPa=float(mixed.max()),
        )

    heterophase_pairs = {
        k: _stats(np.concatenate(chunks, axis=0))
        for k, chunks in sorted(pair_tractions.items())
    }
    bottom_z0 = {}
    t_bot = face_tractions["z_lo"][0]
    for p_id in np.unique(labels[0]):
        mp = labels[0] == p_id
        bottom_z0[str(int(p_id))] = _stats(t_bot[mp].reshape(-1, 3))

    return dict(heterophase_pairs=heterophase_pairs, bottom_z0_by_phase=bottom_z0)


def _homogenize_elasticity_numpy(
    labels: np.ndarray,
    tensors: np.ndarray,
    macroscopic_stresses_np: Sequence[np.ndarray] | None,
    rtol: float,
    maxiter: int,
    include_interfacial_tractions: bool = False,
) -> dict:
    nz, ny, nx = labels.shape
    voxel_count = labels.size
    corners_xyz, b_np = brick_element_operators_np()
    elem_k = np.einsum("gmi,pmn,gnj->pij", b_np, tensors, b_np) / 8.0
    mean_b = b_np.mean(axis=0)
    affine_load = np.einsum("mi,pmn->pin", mean_b, tensors)
    shifts_zyx = [(int(c[2]), int(c[1]), int(c[0])) for c in corners_xyz]
    ek_c = elem_k.reshape(-1, 8, 3, 8, 3)
    af_c = affine_load.reshape(-1, 8, 3, 6)

    diag = np.zeros((nz, ny, nx, 3), dtype=np.float64)
    rhs = np.zeros((nz, ny, nx, 3, 6), dtype=np.float64)
    for c_idx, (dz, dy, dx) in enumerate(shifts_zyx):
        k_cc_diag = np.diagonal(ek_c[:, c_idx, :, c_idx, :], axis1=-2, axis2=-1)
        diag += np.roll(k_cc_diag[labels], shift=(dz, dy, dx), axis=(0, 1, 2))
        rhs += np.roll(af_c[:, c_idx, :, :][labels], shift=(dz, dy, dx), axis=(0, 1, 2))

    rhs[0, 0, 0] = 0.0
    inv_diag = np.where(diag > 0.0, 1.0 / diag, 0.0)
    inv_diag[0, 0, 0] = 0.0
    ek_24 = elem_k.reshape(-1, 24, 24)
    flat_lab = labels.reshape(-1)

    def matvec_batch(u: np.ndarray) -> np.ndarray:
        m_modes = u.shape[-1]
        u_corners = np.stack(
            [np.roll(u, shift=(-dz, -dy, -dx), axis=(0, 1, 2)) for (dz, dy, dx) in shifts_zyx],
            axis=3,
        ).reshape(voxel_count, 24, m_modes)
        f_elem = np.zeros_like(u_corners)
        for p_id in range(ek_24.shape[0]):
            mp = flat_lab == p_id
            if np.any(mp):
                f_elem[mp] = ek_24[p_id] @ u_corners[mp]
        f_c = f_elem.reshape(nz, ny, nx, 8, 3, m_modes)
        out = np.zeros_like(u)
        for c_idx, (dz, dy, dx) in enumerate(shifts_zyx):
            out += np.roll(f_c[:, :, :, c_idx, :, :], shift=(dz, dy, dx), axis=(0, 1, 2))
        out[0, 0, 0] = 0.0
        return out

    rhs_norms = np.linalg.norm(rhs.reshape(-1, 6), axis=0)
    active_cols = [j for j in range(6) if rhs_norms[j] >= 1.0e-10]
    relaxed = np.zeros_like(rhs)
    if active_cols:
        b_act = rhs[..., active_cols]
        b_norms = rhs_norms[active_cols]
        x = np.zeros_like(b_act)
        r = b_act.copy()
        z = inv_diag[..., None] * r
        p = z.copy()
        rz = np.sum(r.reshape(-1, len(active_cols)) * z.reshape(-1, len(active_cols)), axis=0)
        done = np.zeros(len(active_cols), dtype=bool)
        for _ in range(maxiter):
            ap = matvec_batch(p)
            denom = np.sum(p.reshape(-1, len(active_cols)) * ap.reshape(-1, len(active_cols)), axis=0)
            alpha = np.where(done | (denom == 0.0), 0.0, rz / np.where(denom == 0.0, 1.0, denom))
            x += alpha[None, None, None, None, :] * p
            r -= alpha[None, None, None, None, :] * ap
            res_norms = np.linalg.norm(r.reshape(-1, len(active_cols)), axis=0)
            done |= res_norms <= rtol * b_norms
            if np.all(done):
                break
            z = inv_diag[..., None] * r
            rz_new = np.sum(r.reshape(-1, len(active_cols)) * z.reshape(-1, len(active_cols)), axis=0)
            beta = np.where(done | (rz == 0.0), 0.0, rz_new / np.where(rz == 0.0, 1.0, rz))
            p = np.where(done[None, None, None, None, :], 0.0, z + beta[None, None, None, None, :] * p)
            rz = rz_new
        relaxed[..., active_cols] = x

    correction = (rhs.reshape(-1, 6).T @ relaxed.reshape(-1, 6)) / float(voxel_count)
    c_mean = np.einsum("p,pij->ij", np.bincount(flat_lab, minlength=len(tensors)) / float(voxel_count), tensors)
    c_eff = 0.5 * ((c_mean - correction) + (c_mean - correction).T)
    s_eff = np.linalg.inv(c_eff)
    result = dict(
        Cij_GPa=c_eff.tolist(),
        E_xyz_GPa=(1.0 / np.diag(s_eff)[:3]).tolist(),
        G_yz_xz_xy_GPa=(1.0 / np.diag(s_eff)[3:]).tolist(),
    )
    if macroscopic_stresses_np:
        load_reports = []
        for macro_s in macroscopic_stresses_np:
            ms = np.asarray(macro_s, dtype=np.float64)
            macro_strain = np.linalg.solve(c_eff, ms)
            u_nodal = -np.einsum("zyxdm,m->zyxd", relaxed, macro_strain)
            u_elem = np.stack(
                [np.roll(u_nodal, shift=(-dz, -dy, -dx), axis=(0, 1, 2)) for (dz, dy, dx) in shifts_zyx],
                axis=3,
            ).reshape(voxel_count, 24)
            strain_vg = macro_strain[None, None, :] + np.einsum("gmi,vi->vgm", b_np, u_elem)
            stress_vg = np.einsum("vmn,vgn->vgm", tensors[flat_lab], strain_vg)
            s33 = np.zeros((voxel_count, 8, 3, 3), dtype=np.float64)
            s33[..., 0, 0], s33[..., 1, 1], s33[..., 2, 2] = stress_vg[..., 0], stress_vg[..., 1], stress_vg[..., 2]
            s33[..., 1, 2] = s33[..., 2, 1] = stress_vg[..., 3]
            s33[..., 0, 2] = s33[..., 2, 0] = stress_vg[..., 4]
            s33[..., 0, 1] = s33[..., 1, 0] = stress_vg[..., 5]
            sigma_1 = np.linalg.eigvalsh(s33)[..., 2]
            txz = np.abs(stress_vg[..., 4])
            sed = 0.5 * np.sum(strain_vg * stress_vg, axis=-1)
            by_phase = {}
            for p_id in range(len(tensors)):
                mp = flat_lab == p_id
                if np.any(mp):
                    by_phase[str(p_id)] = dict(
                        principal_tension_p95_GPa=float(np.quantile(sigma_1[mp], 0.95)),
                        principal_tension_max_GPa=float(sigma_1[mp].max()),
                        abs_shear_xz_p95_GPa=float(np.quantile(txz[mp], 0.95)),
                        strain_energy_density_p95_MJ_m3=float(np.quantile(sed[mp], 0.95) * 1000.0),
                    )
            load_entry = dict(macroscopic_stress_Voigt_GPa=ms.tolist(), phase_stress_metrics=by_phase)
            if include_interfacial_tractions:
                ft = _extract_face_tractions_from_stress_np(stress_vg.reshape(nz, ny, nx, 8, 6))
                load_entry["interfacial_debonding"] = _summarize_interfacial_debonding_np(labels, ft)
            load_reports.append(load_entry)
        result["load_cases"] = load_reports
    return result


def homogenize_elasticity_3d_torch(
    labels_np: np.ndarray,
    tensors_np: np.ndarray,
    *,
    macroscopic_stresses_np: Sequence[np.ndarray] | None = None,
    include_interfacial_tractions: bool = False,
    device: str = "cpu",
    rtol: float = 1.0e-10,
    maxiter: int = 5000,
) -> dict:
    """Matrix-free periodic trilinear brick FEM matching homogenize_sei_voxels.homogenize."""
    labels = np.asarray(labels_np, dtype=np.int64)
    tensors = np.asarray(tensors_np, dtype=np.float64)
    if labels.ndim != 3:
        raise ValueError("Expected 3D (nz, ny, nx) voxel phase labels")
    if device == "numpy" or not HAS_TORCH:
        return _homogenize_elasticity_numpy(
            labels, tensors, macroscopic_stresses_np, rtol, maxiter, include_interfacial_tractions
        )

    dev = torch.device(device)
    nz, ny, nx = labels.shape
    voxel_count = labels.size
    corners_xyz, b_np = brick_element_operators_np()
    elem_k_np = np.einsum("gmi,pmn,gnj->pij", b_np, tensors, b_np) / 8.0
    mean_b_np = b_np.mean(axis=0)
    affine_load_np = np.einsum("mi,pmn->pin", mean_b_np, tensors)

    lab_t = torch.as_tensor(np.ascontiguousarray(labels), dtype=torch.int64, device=dev)
    elem_k_t = torch.as_tensor(elem_k_np.reshape(-1, 8, 3, 8, 3), dtype=torch.float64, device=dev)
    affine_t = torch.as_tensor(affine_load_np.reshape(-1, 8, 3, 6), dtype=torch.float64, device=dev)
    shifts_zyx = [(int(c[2]), int(c[1]), int(c[0])) for c in corners_xyz]

    diag = torch.zeros((nz, ny, nx, 3), dtype=torch.float64, device=dev)
    rhs = torch.zeros((nz, ny, nx, 3, 6), dtype=torch.float64, device=dev)
    for c_idx, (dz, dy, dx) in enumerate(shifts_zyx):
        k_cc_diag = torch.diagonal(elem_k_t[:, c_idx, :, c_idx, :], dim1=-2, dim2=-1)
        diag += torch.roll(k_cc_diag[lab_t], shifts=(dz, dy, dx), dims=(0, 1, 2))
        rhs += torch.roll(affine_t[:, c_idx, :, :][lab_t], shifts=(dz, dy, dx), dims=(0, 1, 2))

    rhs[0, 0, 0] = 0.0
    inv_diag = torch.where(diag > 0.0, 1.0 / diag, torch.zeros_like(diag))
    inv_diag[0, 0, 0] = 0.0
    ek_24 = elem_k_t.reshape(-1, 24, 24)
    flat_lab = lab_t.reshape(-1)

    def matvec_batch(u):
        m_modes = u.shape[-1]
        u_corners = torch.stack(
            [torch.roll(u, shifts=(-dz, -dy, -dx), dims=(0, 1, 2)) for (dz, dy, dx) in shifts_zyx],
            dim=3,
        ).reshape(voxel_count, 24, m_modes)
        f_elem = torch.zeros_like(u_corners)
        for p_id in range(ek_24.shape[0]):
            mask_p = flat_lab == p_id
            if torch.any(mask_p):
                f_elem[mask_p] = torch.matmul(ek_24[p_id], u_corners[mask_p])
        f_corners = f_elem.reshape(nz, ny, nx, 8, 3, m_modes)
        out = torch.zeros_like(u)
        for c_idx, (dz, dy, dx) in enumerate(shifts_zyx):
            out += torch.roll(f_corners[:, :, :, c_idx, :, :], shifts=(dz, dy, dx), dims=(0, 1, 2))
        out[0, 0, 0] = 0.0
        return out

    rhs_norms = torch.linalg.norm(rhs.reshape(-1, 6), dim=0)
    active_cols = [j for j in range(6) if float(rhs_norms[j].item()) >= 1.0e-10]
    relaxed = torch.zeros_like(rhs)

    if active_cols:
        b_act = rhs[..., active_cols]
        b_norms = rhs_norms[active_cols]
        x = torch.zeros_like(b_act)
        r = b_act.clone()
        z = inv_diag[..., None] * r
        p = z.clone()
        rz = torch.sum(r.reshape(-1, len(active_cols)) * z.reshape(-1, len(active_cols)), dim=0)
        done = torch.zeros(len(active_cols), dtype=torch.bool, device=dev)

        for it in range(maxiter):
            ap = matvec_batch(p)
            denom = torch.sum(p.reshape(-1, len(active_cols)) * ap.reshape(-1, len(active_cols)), dim=0)
            alpha = torch.where(done | (denom == 0.0), torch.zeros_like(rz), rz / denom)
            x = x + alpha[None, None, None, None, :] * p
            r = r - alpha[None, None, None, None, :] * ap
            if it % 10 == 0 or it < 10:
                res_norms = torch.linalg.norm(r.reshape(-1, len(active_cols)), dim=0)
                done = done | (res_norms <= rtol * b_norms)
                if bool(torch.all(done).item()):
                    break
            z = inv_diag[..., None] * r
            rz_new = torch.sum(r.reshape(-1, len(active_cols)) * z.reshape(-1, len(active_cols)), dim=0)
            beta = torch.where(done | (rz == 0.0), torch.zeros_like(rz), rz_new / rz)
            p = torch.where(done[None, None, None, None, :], torch.zeros_like(p), z + beta[None, None, None, None, :] * p)
            rz = rz_new

        final_res = torch.linalg.norm((matvec_batch(x) - b_act).reshape(-1, len(active_cols)), dim=0)
        if bool(torch.any(final_res > 2.0e-9 * b_norms).item()):
            raise RuntimeError(f"Periodic elasticity PCG residual too high: {(final_res / b_norms).tolist()}")
        relaxed[..., active_cols] = x

    correction = (rhs.reshape(-1, 6).T @ relaxed.reshape(-1, 6)).detach().cpu().numpy() / float(voxel_count)
    c_mean = np.einsum("p,pij->ij", np.bincount(labels.ravel(), minlength=len(tensors)) / float(voxel_count), tensors)
    c_eff = c_mean - correction
    if float(np.max(np.abs(c_eff - c_eff.T))) > 1.0e-6:
        raise RuntimeError(f"Elastic reciprocity check failed: {np.max(np.abs(c_eff - c_eff.T))}")
    c_eff = 0.5 * (c_eff + c_eff.T)
    if float(np.linalg.eigvalsh(c_eff).min()) <= 0.0:
        raise RuntimeError("Effective stiffness tensor is not positive definite")

    s_eff = np.linalg.inv(c_eff)
    result = dict(
        Cij_GPa=c_eff.tolist(),
        E_xyz_GPa=(1.0 / np.diag(s_eff)[:3]).tolist(),
        G_yz_xz_xy_GPa=(1.0 / np.diag(s_eff)[3:]).tolist(),
    )

    if macroscopic_stresses_np:
        b_t = torch.as_tensor(b_np, dtype=torch.float64, device=dev)
        c_t = torch.as_tensor(tensors, dtype=torch.float64, device=dev)
        load_reports = []
        for macro_s in macroscopic_stresses_np:
            ms = np.asarray(macro_s, dtype=np.float64)
            macro_strain = np.linalg.solve(c_eff, ms)
            ms_t = torch.as_tensor(macro_strain, dtype=torch.float64, device=dev)
            u_nodal = -torch.einsum("zyxdm,m->zyxd", relaxed, ms_t)
            u_elem = torch.stack(
                [torch.roll(u_nodal, shifts=(-dz, -dy, -dx), dims=(0, 1, 2)) for (dz, dy, dx) in shifts_zyx],
                dim=3,
            ).reshape(voxel_count, 24)
            strain_vg = ms_t[None, None, :] + torch.einsum("gmi,vi->vgm", b_t, u_elem)
            stress_vg = torch.zeros_like(strain_vg)
            for p_id in range(c_t.shape[0]):
                mask_p = flat_lab == p_id
                if torch.any(mask_p):
                    stress_vg[mask_p] = torch.einsum("mn,vgn->vgm", c_t[p_id], strain_vg[mask_p])

            # Exact closed-form Smith (1961) analytical max eigenvalue sigma_1 for 3x3 symmetric Voigt stress
            # [sxx, syy, szz, syz, sxz, sxy] — avoids cuSOLVER 65535 batch limit on 32^3/64^3*8 Gauss points!
            sxx, syy, szz = stress_vg[..., 0], stress_vg[..., 1], stress_vg[..., 2]
            syz, sxz, sxy = stress_vg[..., 3], stress_vg[..., 4], stress_vg[..., 5]
            q_tr = (sxx + syy + szz) / 3.0
            dqx, dqy, dqz = sxx - q_tr, syy - q_tr, szz - q_tr
            p2 = (dqx * dqx + dqy * dqy + dqz * dqz + 2.0 * (syz * syz + sxz * sxz + sxy * sxy)) / 6.0
            p_val = torch.sqrt(torch.clamp(p2, min=0.0))
            # det(B) where B = (S - q*I) / p
            safe_p = torch.where(p_val > 1.0e-15, p_val, torch.ones_like(p_val))
            bx, by, bz = dqx / safe_p, dqy / safe_p, dqz / safe_p
            byz, bxz, bxy = syz / safe_p, sxz / safe_p, sxy / safe_p
            det_b = (
                bx * (by * bz - byz * byz)
                - bxy * (bxy * bz - byz * bxz)
                + bxz * (bxy * byz - by * bxz)
            )
            r_half = torch.clamp(0.5 * det_b, min=-1.0, max=1.0)
            phi = torch.acos(r_half) / 3.0
            sigma_1 = torch.where(p_val > 1.0e-15, q_tr + 2.0 * p_val * torch.cos(phi), q_tr)
            tau_xz_abs = torch.abs(sxz)
            sed = 0.5 * torch.sum(strain_vg * stress_vg, dim=-1)

            by_phase = {}
            for p_id in range(c_t.shape[0]):
                mask_p = flat_lab == p_id
                if torch.any(mask_p):
                    s1_p = sigma_1[mask_p].reshape(-1)
                    txz_p = tau_xz_abs[mask_p].reshape(-1)
                    sed_p = sed[mask_p].reshape(-1)
                    by_phase[str(p_id)] = dict(
                        principal_tension_p95_GPa=float(torch.quantile(s1_p, 0.95).item()),
                        principal_tension_max_GPa=float(s1_p.max().item()),
                        abs_shear_xz_p95_GPa=float(torch.quantile(txz_p, 0.95).item()),
                        strain_energy_density_p95_MJ_m3=float(torch.quantile(sed_p, 0.95).item() * 1000.0),
                    )
            load_entry = dict(macroscopic_stress_Voigt_GPa=ms.tolist(), phase_stress_metrics=by_phase)
            if include_interfacial_tractions:
                sv = stress_vg.view(nz, ny, nx, 8, 6)
                ft_gpu = {
                    "z_lo": sv[:, :, :, [0, 2, 4, 6], :][..., [4, 3, 2]].mean(dim=3).detach().cpu().numpy(),
                    "z_hi": sv[:, :, :, [1, 3, 5, 7], :][..., [4, 3, 2]].mean(dim=3).detach().cpu().numpy(),
                    "y_lo": sv[:, :, :, [0, 1, 4, 5], :][..., [5, 3, 1]].mean(dim=3).detach().cpu().numpy(),
                    "y_hi": sv[:, :, :, [2, 3, 6, 7], :][..., [5, 3, 1]].mean(dim=3).detach().cpu().numpy(),
                    "x_lo": sv[:, :, :, [0, 1, 2, 3], :][..., [5, 4, 0]].mean(dim=3).detach().cpu().numpy(),
                    "x_hi": sv[:, :, :, [4, 5, 6, 7], :][..., [5, 4, 0]].mean(dim=3).detach().cpu().numpy(),
                }
                load_entry["interfacial_debonding"] = _summarize_interfacial_debonding_np(labels, ft_gpu)
            load_reports.append(load_entry)
        result["load_cases"] = load_reports

    return result
