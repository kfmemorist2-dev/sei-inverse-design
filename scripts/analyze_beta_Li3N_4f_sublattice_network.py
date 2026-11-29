"""Prove and quantify the pure Wyckoff-4f 3D vacancy percolation network [1, 2] in beta-Li3N (P6_3/mmc)
and build exact P6_3/mmc symmetry maps from P40 site-19/site-15 endpoints to class-1 (8<->18) and class-2 (8<->20) CI-NEB pairs.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "scripts"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from analyze_all_phase_transport_tensors import load_polymorph_parent
from periodic_graph_contract import periodic_connectivity
from periodic_kinetic_network import (
    conditional_ionic_conductivity,
    expand_undirected_hops_equal_sites,
    solve_periodic_vacancy_diffusivity,
)


def build_symmetry_map_from_site(ref_poscar: Path, source_li_site: int, target_li_sites: list[int]) -> dict:
    atoms = read(ref_poscar, format="vasp")
    struct = Structure.from_file(ref_poscar)
    sga = SpacegroupAnalyzer(struct, symprec=1.0e-5)
    lattice = atoms.cell.array
    scaled = atoms.get_scaled_positions(wrap=False)
    symbols = np.asarray(atoms.get_chemical_symbols())

    mappings = {}
    for target in target_li_sites:
        best = None
        for op in sga.get_symmetry_operations(cartesian=False):
            mapped_cart = op.operate_multi(scaled) @ lattice
            _, dists = find_mic((mapped_cart[:, None] - atoms.positions[None, :]).reshape(-1, 3), lattice, pbc=True)
            dmat = dists.reshape((len(atoms), len(atoms)))
            dmat[symbols[:, None] != symbols[None, :]] = np.inf
            rows, cols = linear_sum_assignment(dmat)
            max_err = float(np.max(dmat[rows, cols]))
            if max_err < 1.0e-5 and int(cols[source_li_site]) == int(target):
                cart_rot = lattice.T @ op.rotation_matrix @ np.linalg.inv(lattice.T)
                best = dict(
                    source_site=source_li_site,
                    target_site=target,
                    max_pristine_mapping_residual_A=max_err,
                    fractional_rotation=op.rotation_matrix.tolist(),
                    fractional_translation=op.translation_vector.tolist(),
                    cartesian_rotation=cart_rot.tolist(),
                )
                break
        if best is None:
            raise RuntimeError(f"No P6_3/mmc operation maps Li site {source_li_site} -> {target}")
        mappings[str(target)] = best
    return mappings


def main() -> None:
    req_path = ROOT / "results/polymorph_Li_hop_requests_v1/requests.json"
    source, = (r for r in json.loads(req_path.read_bytes())["phases"] if r["phase"] == "beta_Li3N_ideal")
    parent = load_polymorph_parent(source)
    classes = source["classes"]
    cell = np.asarray(parent.lattice.matrix, dtype=float)
    vol_a3 = float(parent.volume)

    li_indices = [i for i, s in enumerate(parent) if s.specie.symbol == "Li"]
    li_coords_all = {i: np.asarray(parent[i].frac_coords, dtype=float) for i in li_indices}

    sga_prim = SpacegroupAnalyzer(parent, symprec=1.0e-5)
    sym_struct = sga_prim.get_symmetrized_structure()
    wyckoff_by_li = {}
    for wyck_symbol, eq_sites in zip(sym_struct.wyckoff_symbols, sym_struct.equivalent_sites):
        if eq_sites[0].specie.symbol == "Li":
            for es in eq_sites:
                for li_idx in li_indices:
                    _, d = find_mic((es.coords - parent[li_idx].coords)[None, :], cell, pbc=True)
                    if float(d[0]) < 1.0e-4:
                        wyckoff_by_li[li_idx] = wyck_symbol

    sites_4f = sorted(k for k, w in wyckoff_by_li.items() if "f" in w)
    sites_2b = sorted(k for k, w in wyckoff_by_li.items() if "b" in w)
    coords_4f = {k: li_coords_all[k] for k in sites_4f}
    idx_4f_map = {old: new for new, old in enumerate(sites_4f)}

    sublattice_cases = {}
    for label, cls_list in (("class_1_only", [1]), ("class_2_only", [2]), ("classes_1_and_2", [1, 2])):
        sel_edges = []
        dists = set()
        for c_idx in cls_list:
            for m in classes[c_idx]["members"]:
                u, v = int(m["initial_parent_site"]), int(m["final_parent_site"])
                img = [int(x) for x in m["image"]]
                dists.add(round(float(m["distance_A"]), 6))
                if u in idx_4f_map and v in idx_4f_map:
                    sel_edges.append((u, v, tuple(img)))
        conn = periodic_connectivity(sites_4f, sel_edges)
        sublattice_cases[label] = dict(
            class_indices=cls_list,
            undirected_edge_count=len(sel_edges),
            hop_distances_A=sorted(dists),
            connectivity_on_4f_sublattice=conn,
        )

    temp_k = 298.15
    kinetic_grid = []
    for e1 in (0.12, 0.18, 0.22, 0.28, 0.35):
        for e2 in (0.12, 0.18, 0.25, 0.35):
            raw_4f = []
            for c_idx, eb in ((1, e1), (2, e2)):
                for m in classes[c_idx]["members"]:
                    raw_4f.append((int(m["initial_parent_site"]), int(m["final_parent_site"]), tuple(int(x) for x in m["image"]), eb))
            hops_4f = expand_undirected_hops_equal_sites(raw_4f)
            res_4f = solve_periodic_vacancy_diffusivity(cell, coords_4f, hops_4f, temp_k)

            # Full 6-site detailed balance with E(2b)=0.3220 eV (audited P40 chunk_18 lower bound)
            de_2b = 0.3220
            site_e_6 = {s: (de_2b if s in sites_2b else 0.0) for s in li_indices}
            directed_6 = list(hops_4f)
            for m in classes[0]["members"]:
                u, v = int(m["initial_parent_site"]), int(m["final_parent_site"])
                img = tuple(int(x) for x in m["image"])
                rimg = tuple(-x for x in img)
                e_ts = de_2b
                directed_6.append(dict(source=u, target=v, image=img, barrier_eV=e_ts - site_e_6[u]))
                directed_6.append(dict(source=v, target=u, image=rimg, barrier_eV=e_ts - site_e_6[v]))
            res_6 = solve_periodic_vacancy_diffusivity(cell, li_coords_all, directed_6, temp_k, site_energies_eV=site_e_6)

            cond_1e3 = conditional_ionic_conductivity(
                res_4f["D_vacancy_tensor_cm2_s"], vol_a3, ideal_li_count_per_cell=6, temperature_K=temp_k, vacancy_site_fraction=1.0e-3
            )
            d4_diag = np.diag(res_4f["D_vacancy_tensor_cm2_s"])
            d6_diag = np.diag(res_6["D_vacancy_tensor_cm2_s"])
            kinetic_grid.append(dict(
                E_class1_4f_tilted_eV=e1,
                E_class2_4f_vertical_eV=e2,
                pure_4f_D_xx_yy_zz_cm2_s=[float(x) for x in d4_diag],
                full_6site_dE0p322_D_xx_yy_zz_cm2_s=[float(x) for x in d6_diag],
                c_axis_sigma_at_cV_1e3_S_cm=float(cond_1e3["sigma_tensor_S_cm"][2][2]),
                ab_plane_sigma_at_cV_1e3_S_cm=float(cond_1e3["sigma_tensor_S_cm"][0][0]),
                meets_2p085e4_baseline_at_cV_1e3=bool(cond_1e3["sigma_tensor_S_cm"][2][2] >= 2.085e-4),
                meets_3p5e5_composite_floor_at_cV_1e3=bool(cond_1e3["sigma_tensor_S_cm"][2][2] >= 3.50e-5),
            ))

    hops_c1_only = expand_undirected_hops_equal_sites([
        (int(m["initial_parent_site"]), int(m["final_parent_site"]), tuple(int(x) for x in m["image"]), 0.20)
        for m in classes[1]["members"]
    ])
    res_c1_only = solve_periodic_vacancy_diffusivity(cell, coords_4f, hops_c1_only, temp_k)

    ref_poscar = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"
    sym_maps = build_symmetry_map_from_site(ref_poscar, source_li_site=19, target_li_sites=[15, 8, 18, 20])

    out_payload = dict(
        generated_date="2026-11-28",
        wyckoff_by_primitive_li_site=wyckoff_by_li,
        stable_4f_primitive_sites=sites_4f,
        unstable_2b_saddle_sites=sites_2b,
        p40_chunk18_audited_2b_above_4f_lower_bound_eV=0.3220,
        sublattice_4f_connectivity=sublattice_cases,
        class1_alone_on_4f_diffusivity_at_0p20eV=dict(
            conducting_rank=res_c1_only["conducting_rank"],
            D_xx_yy_zz_cm2_s=[float(x) for x in np.diag(res_c1_only["D_vacancy_tensor_cm2_s"])],
        ),
        kinetic_4f_vs_6site_grid=kinetic_grid,
        p63mmc_symmetry_endpoint_maps_from_P40_site19=sym_maps,
    )
    out_path = ROOT / "results/beta_Li3N_4f_sublattice_breakthrough_20261128.json"
    out_path.write_text(json.dumps(out_payload, indent=2) + "\n", encoding="utf-8")

    print("Wyckoff sites:", wyckoff_by_li)
    for k, v in sublattice_cases.items():
        c = v["connectivity_on_4f_sublattice"]
        print(
            f"4f sublattice [{k}]: distances={v['hop_distances_A']} A | "
            f"ranks={[comp['periodic_translation_rank'] for comp in c['components']]} | "
            f"all_sites_3D={c['all_sites_in_3D_periodic_components']} | single_3D={c['single_connected_lifted_periodic_graph']}"
        )
    print("Class 1 ALONE (0.20 eV) on 4f D_diag:", [f"{x:.3e}" for x in np.diag(res_c1_only["D_vacancy_tensor_cm2_s"])])
    for r in kinetic_grid:
        if r["E_class1_4f_tilted_eV"] in (0.18, 0.22, 0.28) and r["E_class2_4f_vertical_eV"] in (0.18, 0.25):
            print(
                f"E1={r['E_class1_4f_tilted_eV']} E2={r['E_class2_4f_vertical_eV']} -> "
                f"pure4f D_c={r['pure_4f_D_xx_yy_zz_cm2_s'][2]:.3e} vs 6site(dE=0.322) D_c={r['full_6site_dE0p322_D_xx_yy_zz_cm2_s'][2]:.3e} | "
                f"sigma_c(cV=1e-3)={r['c_axis_sigma_at_cV_1e3_S_cm']:.3e} S/cm"
            )
    print("Symmetry map max residuals from P40 site 19 -> {15, 8, 18, 20}:", {k: v["max_pristine_mapping_residual_A"] for k, v in sym_maps.items()})


if __name__ == "__main__":
    main()
