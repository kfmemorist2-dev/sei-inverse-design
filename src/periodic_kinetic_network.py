"""Exact homogenized vacancy diffusivity and conditional conductivity tensors on periodic crystal site graphs.

Solves the steady-state periodic linear-response (Kipnis-Varadhan / Allnatt-Lidiard) master equation
including internal non-Bravais sublattice probability/potential relaxation:

    sum_{e=(i->j, R)} w_e * (chi_{j,alpha} - chi_{i,alpha} + dr_{e,alpha}) = 0

    D_V = (1/2) * sum_{e=(i->j, R)} w_e * (dr_e + chi_j - chi_i) (x) (dr_e + chi_j - chi_i)
        = D_uncorr - chi^T L chi

where w_e = p_i^eq * Gamma_e = p_j^eq * Gamma_{rev(e)} under microscopic detailed balance.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Iterable

import numpy as np

SCRIPTS_DIR = Path(__file__).resolve().parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from periodic_graph_contract import periodic_connectivity

ELEMENTARY_CHARGE_C = 1.602176634e-19
BOLTZMANN_J_K = 1.380649e-23
EV_TO_J = 1.602176634e-19
KB_EV_K = BOLTZMANN_J_K / EV_TO_J
ANGSTROM2_TO_CM2 = 1e-16
ANGSTROM3_TO_CM3 = 1e-24


def solve_periodic_vacancy_diffusivity(
    lattice_matrix_A,
    site_frac_coords: dict[int, Iterable[float]],
    directed_hops: list[dict],
    temperature_K: float,
    *,
    site_energies_eV: dict[int, float] | None = None,
    attempt_frequency_Hz: float = 1.0e13,
    detailed_balance_tol_eV: float = 1.0e-5,
) -> dict:
    """Compute the exact 3x3 homogenized single-vacancy diffusivity tensor in cm^2/s.

    Parameters
    ----------
    lattice_matrix_A : (3, 3) array-like
        Row-wise lattice vectors in Angstrom (pymatgen / ASE convention).
    site_frac_coords : dict[int, sequence of 3 floats]
        Fractional coordinates of active Li sites keyed by integer site ID.
    directed_hops : list of dict
        Each dict contains:
        - 'source': int site ID
        - 'target': int site ID
        - 'image': (3,) integer lattice translation R such that dr = (x_target + R - x_source) @ L
        - 'barrier_eV': non-negative activation barrier for source -> target + R
        Reverse hops MUST either be explicitly present (and satisfy detailed balance) or use
        `expand_undirected_hops` beforehand.
    temperature_K : float
        Absolute temperature (> 0).
    site_energies_eV : dict[int, float], optional
        Relative defect site energies E_i (eV). Defaults to 0.0 for all sites.
    attempt_frequency_Hz : float
        Harmonic transition-state prefactor nu_0 in Hz (> 0).
    """
    cell = np.asarray(lattice_matrix_A, dtype=float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or abs(np.linalg.det(cell)) <= 1e-12:
        raise ValueError("Expected a finite non-singular 3x3 lattice matrix in Angstrom")
    if not (math.isfinite(temperature_K) and temperature_K > 0):
        raise ValueError("Positive finite temperature_K required")
    if not (math.isfinite(attempt_frequency_Hz) and attempt_frequency_Hz > 0):
        raise ValueError("Positive finite attempt_frequency_Hz required")
    if not site_frac_coords:
        raise ValueError("Non-empty site_frac_coords required")

    sites = sorted(int(k) for k in site_frac_coords)
    site_to_idx = {s: idx for idx, s in enumerate(sites)}
    m_sites = len(sites)
    frac = np.zeros((m_sites, 3), dtype=float)
    for s in sites:
        coords = np.asarray(site_frac_coords[s], dtype=float)
        if coords.shape != (3,) or not np.isfinite(coords).all():
            raise ValueError(f"Invalid fractional coordinates for site {s}")
        frac[site_to_idx[s]] = coords

    energies = np.zeros(m_sites, dtype=float)
    if site_energies_eV is not None:
        for s in sites:
            if s not in site_energies_eV or not math.isfinite(site_energies_eV[s]):
                raise ValueError(f"Missing or non-finite site energy for site {s}")
            energies[site_to_idx[s]] = float(site_energies_eV[s])

    kbt = KB_EV_K * float(temperature_K)
    shifted_e = energies - energies.min()
    boltz = np.exp(-shifted_e / kbt)
    p_eq = boltz / boltz.sum()

    # Index directed hops and enforce exact reverse pairing + microscopic detailed balance.
    hop_map: dict[tuple[int, int, tuple[int, int, int]], float] = {}
    for h in directed_hops:
        u = int(h["source"])
        v = int(h["target"])
        img_arr = np.asarray(h["image"])
        if u not in site_to_idx or v not in site_to_idx:
            raise ValueError(f"Hop references unknown site: {u} -> {v}")
        if img_arr.shape != (3,) or not np.all(img_arr == img_arr.astype(int)):
            raise ValueError(f"Integer 3-vector image required, got {h['image']}")
        img = tuple(int(x) for x in img_arr)
        if u == v and img == (0, 0, 0):
            raise ValueError("Zero-displacement self-hop is unphysical")
        eb = float(h["barrier_eV"])
        if not math.isfinite(eb) or eb < -1e-12:
            raise ValueError(f"Non-negative finite barrier_eV required, got {eb}")
        eb = max(0.0, eb)
        key = (u, v, img)
        if key in hop_map and abs(hop_map[key] - eb) > detailed_balance_tol_eV:
            raise ValueError(f"Duplicate directed hop {key} with conflicting barriers")
        hop_map[key] = eb

    undirected_edges = []
    seen_undir = set()
    laplacian = np.zeros((m_sites, m_sites), dtype=float)
    drift_imbalance = np.zeros((m_sites, 3), dtype=float)
    d_uncorr_A2_s = np.zeros((3, 3), dtype=float)

    for (u, v, img), eb_fwd in hop_map.items():
        rev_key = (v, u, (-img[0], -img[1], -img[2]))
        if rev_key not in hop_map:
            raise ValueError(f"Missing reverse hop for {u}->{v} image {img}")
        eb_rev = hop_map[rev_key]
        iu, iv = site_to_idx[u], site_to_idx[v]
        ts_fwd = energies[iu] + eb_fwd
        ts_rev = energies[iv] + eb_rev
        if abs(ts_fwd - ts_rev) > detailed_balance_tol_eV:
            raise ValueError(
                f"Detailed balance violated on {u}<->{v} {img}: "
                f"E_u+Eb_fwd={ts_fwd:.6f} vs E_v+Eb_rev={ts_rev:.6f} eV"
            )
        # Symmetrized transition-state energy preserves exact Hermitian symmetry of L.
        ts_sym = 0.5 * (ts_fwd + ts_rev)
        # w_e = p_u^eq * nu_0 * exp(-(E_TS - E_u)/kBT) = (nu_0 / Z) * exp(-(E_TS - E_min)/kBT)
        w_e = float(attempt_frequency_Hz) * math.exp(-(ts_sym - energies.min()) / kbt) / float(boltz.sum())
        dr = (frac[iv] + np.asarray(img, dtype=float) - frac[iu]) @ cell
        d_uncorr_A2_s += 0.5 * w_e * np.outer(dr, dr)
        drift_imbalance[iu] += w_e * dr
        laplacian[iu, iu] += w_e
        laplacian[iu, iv] -= w_e

        undir_key = min((u, v, img), rev_key)
        if undir_key not in seen_undir:
            seen_undir.add(undir_key)
            undirected_edges.append(undir_key)

    # Symmetrize round-off on L and solve L chi = -drift_imbalance?
    # Check sign: sum_{e from i} w_e (dr_e + chi_j - chi_i) = drift_imbalance[i] - (L @ chi)[i] = 0
    # => L @ chi = drift_imbalance!
    laplacian = 0.5 * (laplacian + laplacian.T)
    chi = np.zeros((m_sites, 3), dtype=float)
    if undirected_edges:
        # Solve on each connected quotient-graph component independently for maximum numerical precision
        topo = periodic_connectivity(sites, undirected_edges)
        for comp in topo["components"]:
            comp_idx = [site_to_idx[s] for s in comp["sites"]]
            if len(comp_idx) <= 1:
                continue
            sub_l = laplacian[np.ix_(comp_idx, comp_idx)]
            sub_b = drift_imbalance[comp_idx]
            eigvals, eigvecs = np.linalg.eigh(sub_l)
            scale = max(float(eigvals.max()), 1e-300)
            keep = eigvals > 1e-12 * scale
            if np.any(keep):
                inv_eigs = np.zeros_like(eigvals)
                inv_eigs[keep] = 1.0 / eigvals[keep]
                sub_chi = (eigvecs * inv_eigs) @ (eigvecs.T @ sub_b)
                chi[comp_idx] = sub_chi
    else:
        topo = periodic_connectivity(sites, [])

    # Evaluate D_V directly as positive semi-definite quadratic form:
    # D_V = (1/2) sum_{directed e} w_e (dr_e + chi_v - chi_u) (x) (dr_e + chi_v - chi_u)
    d_hom_A2_s = np.zeros((3, 3), dtype=float)
    for (u, v, img), eb_fwd in hop_map.items():
        rev_key = (v, u, (-img[0], -img[1], -img[2]))
        iu, iv = site_to_idx[u], site_to_idx[v]
        ts_sym = 0.5 * (energies[iu] + eb_fwd + energies[iv] + hop_map[rev_key])
        w_e = float(attempt_frequency_Hz) * math.exp(-(ts_sym - energies.min()) / kbt) / float(boltz.sum())
        dr = (frac[iv] + np.asarray(img, dtype=float) - frac[iu]) @ cell
        eff_step = dr + chi[iv] - chi[iu]
        d_hom_A2_s += 0.5 * w_e * np.outer(eff_step, eff_step)

    d_hom_A2_s = 0.5 * (d_hom_A2_s + d_hom_A2_s.T)
    d_uncorr_A2_s = 0.5 * (d_uncorr_A2_s + d_uncorr_A2_s.T)

    d_hom_cm2_s = d_hom_A2_s * ANGSTROM2_TO_CM2
    d_uncorr_cm2_s = d_uncorr_A2_s * ANGSTROM2_TO_CM2
    eigvals_cm2_s, eigvecs = np.linalg.eigh(d_hom_cm2_s)
    # Clean numerical noise below 1e-13 of the largest uncorr eigenvalue
    ref_scale = max(float(np.linalg.eigvalsh(d_uncorr_cm2_s).max()), 0.0)
    tol = 1e-12 * ref_scale
    eigvals_clean = np.where(eigvals_cm2_s <= tol, 0.0, eigvals_cm2_s)
    d_hom_clean = (eigvecs * eigvals_clean) @ eigvecs.T
    d_hom_clean = 0.5 * (d_hom_clean + d_hom_clean.T)

    conducting_rank = int(np.sum(eigvals_clean > 0.0))
    d_iso = float(np.trace(d_hom_clean) / 3.0)
    d_uncorr_iso = float(np.trace(d_uncorr_cm2_s) / 3.0)
    anisotropy_3d = float(eigvals_clean[-1] / eigvals_clean[0]) if conducting_rank == 3 and eigvals_clean[0] > 0 else None
    relaxation_factor = float(d_iso / d_uncorr_iso) if d_uncorr_iso > 0 else 0.0

    return dict(
        temperature_K=float(temperature_K),
        attempt_frequency_Hz=float(attempt_frequency_Hz),
        active_site_count=m_sites,
        directed_hop_count=len(hop_map),
        undirected_edge_count=len(undirected_edges),
        equilibrium_site_probabilities={int(s): float(p_eq[site_to_idx[s]]) for s in sites},
        D_vacancy_tensor_cm2_s=d_hom_clean.tolist(),
        D_vacancy_uncorrelated_tensor_cm2_s=d_uncorr_cm2_s.tolist(),
        D_vacancy_eigenvalues_cm2_s=eigvals_clean.tolist(),
        D_vacancy_principal_axes_Cartesian=eigvecs.T.tolist(),
        D_vacancy_isotropic_cm2_s=d_iso,
        D_vacancy_uncorrelated_isotropic_cm2_s=d_uncorr_iso,
        sublattice_relaxation_factor_trace=relaxation_factor,
        conducting_rank=conducting_rank,
        anisotropy_max_over_min_3D=anisotropy_3d,
        topology=topo,
    )


def expand_undirected_hops_equal_sites(undirected_edges: list[tuple[int, int, tuple[int, int, int], float]]) -> list[dict]:
    """Expand symmetric undirected edges (u, v, image, barrier_eV) into forward+reverse directed hops."""
    directed = []
    for u, v, img, barrier in undirected_edges:
        r = tuple(int(x) for x in img)
        directed.append(dict(source=int(u), target=int(v), image=r, barrier_eV=float(barrier)))
        directed.append(dict(source=int(v), target=int(u), image=(-r[0], -r[1], -r[2]), barrier_eV=float(barrier)))
    return directed


def conditional_ionic_conductivity(
    d_vacancy_tensor_cm2_s,
    cell_volume_A3: float,
    ideal_li_count_per_cell: float,
    temperature_K: float,
    vacancy_site_fraction: float,
    *,
    charge_correlation_factor: float = 1.0,
) -> dict:
    """Convert single-vacancy diffusivity tensor D_V (cm^2/s) into conditioned Li+ conductivity tensor (S/cm).

    Uses dilute site-blocking Nernst-Einstein relation for single-vacancy hopping:
        sigma = n_Li_ideal * c_V * (1 - c_V) * e^2 * f_I * D_V / (k_B * T)

    Never claims equilibrium carrier admission; `production_transport_admitted` is strictly False.
    """
    d_mat = np.asarray(d_vacancy_tensor_cm2_s, dtype=float)
    if d_mat.shape != (3, 3) or not np.isfinite(d_mat).all():
        raise ValueError("Expected finite 3x3 D_vacancy_tensor_cm2_s")
    if not (math.isfinite(cell_volume_A3) and cell_volume_A3 > 0):
        raise ValueError("Positive cell_volume_A3 required")
    if not (math.isfinite(ideal_li_count_per_cell) and ideal_li_count_per_cell > 0):
        raise ValueError("Positive ideal_li_count_per_cell required")
    if not (math.isfinite(temperature_K) and temperature_K > 0):
        raise ValueError("Positive temperature_K required")
    if not (math.isfinite(vacancy_site_fraction) and 0.0 <= vacancy_site_fraction < 1.0):
        raise ValueError("vacancy_site_fraction must lie in [0, 1)")
    if not (math.isfinite(charge_correlation_factor) and charge_correlation_factor > 0):
        raise ValueError("Positive charge_correlation_factor required")

    n_li_cm3 = float(ideal_li_count_per_cell) / (float(cell_volume_A3) * ANGSTROM3_TO_CM3)
    prefactor = (
        n_li_cm3
        * float(vacancy_site_fraction)
        * (1.0 - float(vacancy_site_fraction))
        * (ELEMENTARY_CHARGE_C ** 2)
        * float(charge_correlation_factor)
        / (BOLTZMANN_J_K * float(temperature_K))
    )
    sigma_tensor = prefactor * d_mat
    eigvals = np.linalg.eigvalsh(0.5 * (sigma_tensor + sigma_tensor.T))
    eigvals = np.where(eigvals < 0.0, 0.0, eigvals)
    return dict(
        vacancy_site_fraction=float(vacancy_site_fraction),
        vacancy_concentration_cm3=float(n_li_cm3 * vacancy_site_fraction),
        ideal_Li_number_density_cm3=n_li_cm3,
        charge_correlation_factor=float(charge_correlation_factor),
        sigma_tensor_S_cm=sigma_tensor.tolist(),
        sigma_eigenvalues_S_cm=eigvals.tolist(),
        sigma_isotropic_S_cm=float(np.trace(sigma_tensor) / 3.0),
        production_transport_admitted=False,
    )
