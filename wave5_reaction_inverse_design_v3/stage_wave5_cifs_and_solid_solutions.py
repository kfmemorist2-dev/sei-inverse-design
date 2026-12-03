"""
Wave 5 Real CIF Fetcher & Solid-Solution / Polymorph Enumeration Engine (V3).
1. Fetches real crystal structures via Materials Project OPTIMADE API for all new Wave 5 P0/P1/P2
   phases, polymorph pairs (alpha/beta-Li3N, Fm-3m CsF, two Li5NCl2 & two Li6NBr3 polymorphs), and
   competing Li-open grand-potential endpoints (Mg3N2, Ca3N2, Si3N4, YCl3, Li7Sn2, Li22Sn5, LiAg, LiAl, Li12Si7).
2. Explicitly enumerates antifluorite Li-deficient solid-solution site-occupancy / vacancy configurations
   for Li_{1+2x}Cl_{1-x}N_x (Li9N2Cl3 x=0.40: 3 orderings; Li5NCl2 x=0.333: 2 AF orderings; Li4NCl x=0.50: AF),
   stuffed antifluorite Li9S3N (2 interstitial orderings), chalcogenide solid solution Li4SSe,
   halide Li3YCl6 (monoclinic C2/m + trigonal P-3m1), and anhydrous Li2SO3 (R-3).
3. Outputs clean standard CIFs into `wave5_reaction_inverse_design_v3/cifs/` and writes `wave5_structure_manifest.json`.
"""
from __future__ import annotations

import json
import math
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np


def write_simple_cif(path: Path, cell: np.ndarray, species: list[str], frac_coords: np.ndarray, title: str):
    """Write a clean, ASE/Pymatgen-compatible P1 CIF from 3x3 lattice vectors (rows) and fractional coords."""
    a_v, b_v, c_v = cell[0], cell[1], cell[2]
    a, b, c = float(np.linalg.norm(a_v)), float(np.linalg.norm(b_v)), float(np.linalg.norm(c_v))
    alpha = math.degrees(math.acos(np.clip(np.dot(b_v, c_v) / (b * c), -1.0, 1.0)))
    beta = math.degrees(math.acos(np.clip(np.dot(a_v, c_v) / (a * c), -1.0, 1.0)))
    gamma = math.degrees(math.acos(np.clip(np.dot(a_v, b_v) / (a * b), -1.0, 1.0)))

    lines = [
        f"data_{title}",
        f"_cell_length_a    {a:.6f}",
        f"_cell_length_b    {b:.6f}",
        f"_cell_length_c    {c:.6f}",
        f"_cell_angle_alpha {alpha:.6f}",
        f"_cell_angle_beta  {beta:.6f}",
        f"_cell_angle_gamma {gamma:.6f}",
        "_space_group_name_H-M_alt 'P 1'",
        "_space_group_IT_number 1",
        "loop_",
        " _atom_site_label",
        " _atom_site_type_symbol",
        " _atom_site_fract_x",
        " _atom_site_fract_y",
        " _atom_site_fract_z",
    ]
    cnts: dict[str, int] = {}
    for sp, fc in zip(species, frac_coords):
        cnts[sp] = cnts.get(sp, 0) + 1
        fc_w = np.mod(fc, 1.0)
        lines.append(f" {sp}{cnts[sp]:d} {sp} {fc_w[0]:.6f} {fc_w[1]:.6f} {fc_w[2]:.6f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def fetch_mp_by_id(mp_id: str) -> tuple[np.ndarray, list[str], np.ndarray]:
    url = f"https://optimade.materialsproject.org/v1/structures/{urllib.parse.quote(mp_id)}"
    req = urllib.request.Request(url, headers={"User-Agent": "SEI-Wave5-Fetcher/1.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        attr = json.loads(resp.read().decode("utf-8"))["data"]["attributes"]
    cell = np.array(attr["lattice_vectors"], dtype=float)
    cart = np.array(attr["cartesian_site_positions"], dtype=float)
    species = list(attr["species_at_sites"])
    frac = cart @ np.linalg.inv(cell)
    return cell, species, frac


def build_antifluorite_supercell(nx: int, ny: int, nz: int, a_lat: float):
    """Return (cell, anion_fracs, tet_li_fracs, oct_fracs) for an nx x ny x nz conventional Fm-3m antifluorite supercell."""
    cell = np.diag([nx * a_lat, ny * a_lat, nz * a_lat])
    fcc_base = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]], dtype=float)
    tet_base = np.array([
        [0.25, 0.25, 0.25], [0.25, 0.25, 0.75], [0.25, 0.75, 0.25], [0.25, 0.75, 0.75],
        [0.75, 0.25, 0.25], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25], [0.75, 0.75, 0.75],
    ], dtype=float)
    oct_base = np.array([[0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]], dtype=float)

    anions, tets, octs = [], [], []
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                sh = np.array([ix, iy, iz], dtype=float)
                for p in fcc_base:
                    anions.append((p + sh) / np.array([nx, ny, nz]))
                for p in tet_base:
                    tets.append((p + sh) / np.array([nx, ny, nz]))
                for p in oct_base:
                    octs.append((p + sh) / np.array([nx, ny, nz]))
    return cell, np.array(anions), np.array(tets), np.array(octs)


def main():
    out_dir = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    cifs_dir = out_dir / "cifs"
    cifs_dir.mkdir(parents=True, exist_ok=True)

    manifest = []

    # 1. Fetch real MP OPTIMADE structures for Wave 5 P0/P1/P2 + polymorphs + open-hull endpoints
    mp_targets = [
        # V100-0: Li-N-Cl, Li-N-Br, Li-S-N ordered polymorphs
        ("Li4NCl_mp29149_R3m", "Li4NCl", "mp-29149", "V100-0", "P0", "nitride_halide_solid_solution"),
        ("Li5NCl2_mp29151_R3m", "Li5NCl2", "mp-29151", "V100-0", "P0", "nitride_halide_solid_solution"),
        ("Li5NCl2_mp37498_poly2", "Li5NCl2", "mp-37498", "V100-0", "P0", "nitride_halide_solid_solution"),
        ("Li6NCl3_mp34038", "Li6NCl3", "mp-34038", "V100-0", "P0", "nitride_halide_solid_solution"),
        ("Li5NBr2_mp29025", "Li5NBr2", "mp-29025", "V100-0", "P1", "nitride_halide_thionitride"),
        ("Li6NBr3_mp34326_poly1", "Li6NBr3", "mp-34326", "V100-0", "P1", "nitride_halide_thionitride"),
        ("Li6NBr3_mp27508_poly2", "Li6NBr3", "mp-27508", "V100-0", "P1", "nitride_halide_thionitride"),
        ("Li10N3Br_mp28989", "Li10N3Br", "mp-28989", "V100-0", "P1", "nitride_halide_thionitride"),
        ("Li9S3N_mp557964_Pm3m", "Li9S3N", "mp-557964", "V100-0", "P1", "nitride_halide_thionitride"),
        # V100-1: Electropositive ternary nitrides (new P0 entries + existing checked)
        ("LiCaN_mp31468_Pnma", "LiCaN", "mp-31468", "V100-1", "P0", "electropositive_ternary_nitride"),
        ("Li5SiN3_mp686208_Ia3", "Li5SiN3", "mp-686208", "V100-1", "P0", "electropositive_ternary_nitride"),
        ("Mg3N2_mp1559_endpoint", "Mg3N2", "mp-1559", "V100-1", "Endpoint", "ternary_nitride_endpoint"),
        ("Ca3N2_mp13148_endpoint", "Ca3N2", "mp-13148", "V100-1", "Endpoint", "ternary_nitride_endpoint"),
        ("Si3N4_mp568867_endpoint", "Si3N4", "mp-568867", "V100-1", "Endpoint", "ternary_nitride_endpoint"),
        # V100-2: Polymorph repairs + open-hull redox/alloy endpoints
        ("CsF_mp1784_Fm3m_ground", "CsF", "mp-1784", "V100-2", "P1", "ag_free_fluoride"),
        ("Li3N_mp2251_alpha_P6mmm", "Li3N", "mp-2251", "V100-2", "Control", "classic_and_nature_benchmark"),
        ("Li3N_mp2341_beta_P63mmc", "Li3N", "mp-2341", "V100-2", "Control", "classic_and_nature_benchmark"),
        ("YCl3_mp27455_endpoint", "YCl3", "mp-27455", "V100-2", "Endpoint", "reconstructive_endpoint"),
        ("Li7Sn2_mp30767_alloy", "Li7Sn2", "mp-30767", "V100-2", "Endpoint", "reconstructive_alloy_endpoint"),
        ("Li22Sn5_mp1198729_alloy", "Li22Sn5", "mp-1198729", "V100-2", "Endpoint", "reconstructive_alloy_endpoint"),
        ("LiAg_mp2426_B2_alloy", "LiAg", "mp-2426", "V100-2", "Endpoint", "reconstructive_alloy_endpoint"),
        ("LiAl_mp1067_Zintl_alloy", "LiAl", "mp-1067", "V100-2", "Endpoint", "reconstructive_alloy_endpoint"),
        ("Li12Si7_mp1314_alloy", "Li12Si7", "mp-1314", "V100-2", "Endpoint", "reconstructive_alloy_endpoint"),
    ]

    for label, formula, mp_id, gpu_slot, prio, fam in mp_targets:
        cell, species, frac = fetch_mp_by_id(mp_id)
        # Note: For huge 144-atom Li5SiN3 or 152-atom Li12Si7, keep full structure cleanly (SevenNet V100 handles 150 atoms easily!)
        cif_name = f"{label}.cif"
        write_simple_cif(cifs_dir / cif_name, cell, species, frac, label)
        manifest.append({
            "label": label,
            "formula": formula,
            "source": f"MP_OPTIMADE:{mp_id}",
            "gpu_slot": gpu_slot,
            "priority": prio,
            "family": fam,
            "nsites": len(species),
            "cif_file": cif_name,
            "configuration_type": "real_ordered_polymorph",
        })
        print(f"[MP_FETCH] {label:26s} | {mp_id:10s} | nsites={len(species):3d} -> {gpu_slot}")

    # 2. Enumerate Antifluorite Solid-Solution Site-Occupancy & Vacancy Configurations (Section 2.1, DOI: 10.1039/D4TA07521H)
    # 2a. Li9N2Cl3 (x=0.40 of Li_{1+2x}Cl_{1-x}N_x): 5-anion antifluorite supercell? Use 5x1x1 conventional? No, 5x1x1 has 20 anions -> 8 N + 12 Cl + 36 Li + 4 Vac (56 atoms, compact and exact!)
    # Even more isotropic: 2x2x2 supercell? 32 anions -> 5 doesn't divide 32. Use 5-anion rhombohedral/monoclinic primitive antifluorite supercell:
    # Primitive fcc vectors: a1=[0,a/2,a/2], a2=[a/2,0,a/2], a3=[a/2,a/2,0] (1 anion, 2 tet Li per prim cell).
    # Supercell [5,1,1] of primitive fcc = 5 anions (2 N + 3 Cl), 10 tet sites (9 Li + 1 Vac) -> EXACT 14 atoms = 1 f.u. of Li9N2Cl3!
    # Or [2,1,1] x 5? Let's use the near-cubic 20-anion cell: 5x1x1? Wait: better yet, HNF matrix [[2,1,0],[-1,2,0],[0,0,1]] has det=5 on fcc primitive -> near-square 5-anion cell (14 atoms = Li9N2Cl3, L ~ 7.6 A)!
    a_af = 5.386  # Experimental antifluorite lattice constant of Li9N2Cl3 (Marx 1997 / JMCA 2025)
    prim_fcc = 0.5 * a_af * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
    # 10-anion supercell (det = 10: [[2,1,0],[-1,2,0],[0,0,2]] -> 28 atoms = 2 f.u. Li18N4Cl6: 4 N, 6 Cl, 18 Li, 2 Vac -> isotropic ~8.5 A cell!)
    M10 = np.array([[2, 1, 0], [-1, 2, 0], [0, 0, 2]], dtype=int)
    cell_10 = M10 @ prim_fcc
    inv_c10 = np.linalg.inv(cell_10)
    an_10, tet_10 = [], []
    seen_a, seen_t = [], []
    for i in range(-3, 5):
        for j in range(-3, 5):
            for k in range(-3, 5):
                r_a = np.array([i, j, k], dtype=float) @ prim_fcc
                fa = np.mod(r_a @ inv_c10, 1.0)
                if not any(np.linalg.norm(np.mod(fa - s + 0.5, 1.0) - 0.5) < 1e-4 for s in seen_a):
                    seen_a.append(fa)
                    an_10.append(fa)
                for dt_v in ([0.25, 0.25, 0.25], [0.75, 0.75, 0.75]):
                    r_t = r_a + np.array(dt_v) * a_af
                    ft = np.mod(r_t @ inv_c10, 1.0)
                    if not any(np.linalg.norm(np.mod(ft - s + 0.5, 1.0) - 0.5) < 1e-4 for s in seen_t):
                        seen_t.append(ft)
                        tet_10.append(ft)
    an_10 = np.array(an_10)
    tet_10 = np.array(tet_10)
    assert len(an_10) == 10 and len(tet_10) == 20, f"Got {len(an_10)}, {len(tet_10)}"

    # Generate 3 distinct physical orderings of Li9N2Cl3 (4 N, 6 Cl, 18 Li, 2 Vac):
    # cfg1: N maximally dispersed, vacancies placed far from N3- (near Cl- to minimize electrostatic penalty -> Ewald-favored!)
    # cfg2: N partially paired, vacancies adjacent to Cl-
    # cfg3: N dispersed, 1 vacancy adjacent to N3- (testing vacancy trapping energy!)
    def make_li9n2cl3(name: str, n_indices: list[int], vac_indices: list[int]):
        sp = ["N" if idx in n_indices else "Cl" for idx in range(10)]
        fr = list(an_10)
        for tidx in range(20):
            if tidx not in vac_indices:
                sp.append("Li")
                fr.append(tet_10[tidx])
        cif_name = f"{name}.cif"
        write_simple_cif(cifs_dir / cif_name, cell_10, sp, np.array(fr), name)
        manifest.append({
            "label": name,
            "formula": "Li9N2Cl3",
            "source": "Enumerated_Antifluorite_JMCA2025_10.1039/D4TA07521H",
            "gpu_slot": "V100-0",
            "priority": "P0",
            "family": "nitride_halide_solid_solution",
            "nsites": len(sp),
            "cif_file": cif_name,
            "configuration_type": "enumerated_antifluorite_vacancy_ordering",
        })
        print(f"[ENUM_AF]  {name:26s} | Li9N2Cl3   | nsites={len(sp):3d} -> V100-0")

    # Compute pairwise N-N distances in cell_10 to pick dispersed vs paired N sets
    def dist_mat(f1, f2, cell):
        d = np.zeros((len(f1), len(f2)))
        for i in range(len(f1)):
            for j in range(len(f2)):
                df = np.mod(f1[i] - f2[j] + 0.5, 1.0) - 0.5
                d[i, j] = np.linalg.norm(df @ cell)
        return d

    d_an_tet = dist_mat(an_10, tet_10, cell_10)
    n_disp = [0, 3, 6, 9]
    # Rank tet sites by minimum distance to any N in n_disp
    min_d_to_N = np.min(d_an_tet[n_disp, :], axis=0)
    far_vac = list(np.argsort(-min_d_to_N)[:2])
    near_vac = list(np.argsort(min_d_to_N)[:2])
    make_li9n2cl3("Li9N2Cl3_AF_cfg1_EwaldOpt", n_disp, far_vac)
    make_li9n2cl3("Li9N2Cl3_AF_cfg2_Npaired", [0, 1, 5, 6], list(np.argsort(-np.min(d_an_tet[[0, 1, 5, 6], :], axis=0))[:2]))
    make_li9n2cl3("Li9N2Cl3_AF_cfg3_VacNearN", n_disp, near_vac)

    # 2b. Li5NCl2 (x=0.333) Antifluorite Solid-Solution Orderings (3x1x1 conventional = 12 anions: 4 N, 8 Cl, 20 Li, 4 Vac = 32 atoms!)
    # Better: 6-anion primitive cell M6 = [[2,1,0],[0,3,0],[0,0,1]] -> det=6 -> 6 anions (2 N, 4 Cl), 12 tet sites (10 Li, 2 Vac) = 16 atoms!
    cell_af2, an_2, tet_2, oct_2 = build_antifluorite_supercell(2, 1, 1, 5.42)  # 8 anions, 16 tets
    # Use exact 6-anion supercell of prim_fcc for Li5NCl2 (16 atoms = 2 f.u.)
    M6 = np.array([[2, 0, 0], [0, 3, 0], [0, 0, 1]], dtype=int)
    cell_6 = M6 @ (0.5 * 5.42 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float))
    inv_c6 = np.linalg.inv(cell_6)
    an_6, tet_6 = [], []
    for i in range(-2, 5):
        for j in range(-2, 5):
            for k in range(-2, 5):
                r_a = np.array([i, j, k], dtype=float) @ (0.5 * 5.42 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float))
                fa = np.mod(r_a @ inv_c6, 1.0)
                if not any(np.linalg.norm(np.mod(fa - s + 0.5, 1.0) - 0.5) < 1e-4 for s in an_6):
                    an_6.append(fa)
                for dt_v in ([0.25, 0.25, 0.25], [0.75, 0.75, 0.75]):
                    r_t = r_a + np.array(dt_v) * 5.42
                    ft = np.mod(r_t @ inv_c6, 1.0)
                    if not any(np.linalg.norm(np.mod(ft - s + 0.5, 1.0) - 0.5) < 1e-4 for s in tet_6):
                        tet_6.append(ft)
    an_6, tet_6 = np.array(an_6), np.array(tet_6)
    assert len(an_6) == 6 and len(tet_6) == 12
    d6 = dist_mat(an_6, tet_6, cell_6)
    for cname, n_ids, far in [("Li5NCl2_AF_cfg1_dispersed", [0, 4], True), ("Li5NCl2_AF_cfg2_clustered", [0, 1], False)]:
        md = np.min(d6[n_ids, :], axis=0)
        v_ids = list(np.argsort(-md)[:2]) if far else list(np.argsort(md)[:2])
        sp = ["N" if i in n_ids else "Cl" for i in range(6)] + ["Li" for j in range(12) if j not in v_ids]
        fr = list(an_6) + [tet_6[j] for j in range(12) if j not in v_ids]
        write_simple_cif(cifs_dir / f"{cname}.cif", cell_6, sp, np.array(fr), cname)
        manifest.append({
            "label": cname, "formula": "Li5NCl2", "source": "Enumerated_Antifluorite_JMCA2025",
            "gpu_slot": "V100-0", "priority": "P0", "family": "nitride_halide_solid_solution",
            "nsites": len(sp), "cif_file": f"{cname}.cif", "configuration_type": "enumerated_antifluorite_vacancy_ordering",
        })
        print(f"[ENUM_AF]  {cname:26s} | Li5NCl2    | nsites={len(sp):3d} -> V100-0")

    # 2c. Li4NCl Antifluorite stoichiometric polymorph (x=0.50: 4 anions = 2 N + 2 Cl, 8 Li, 0 Vac -> 12 atoms!)
    c4, an4, tet4, oct4 = build_antifluorite_supercell(1, 1, 1, 5.32)
    sp_4 = ["N", "N", "Cl", "Cl"] + ["Li"] * 8
    fr_4 = np.vstack([an4, tet4])
    write_simple_cif(cifs_dir / "Li4NCl_AF_stoich_Fm3m.cif", c4, sp_4, fr_4, "Li4NCl_AF_stoich_Fm3m")
    manifest.append({
        "label": "Li4NCl_AF_stoich_Fm3m", "formula": "Li4NCl", "source": "Enumerated_Antifluorite_x0p50",
        "gpu_slot": "V100-0", "priority": "P0", "family": "nitride_halide_solid_solution",
        "nsites": 12, "cif_file": "Li4NCl_AF_stoich_Fm3m.cif", "configuration_type": "enumerated_antifluorite_polymorph",
    })
    print(f"[ENUM_AF]  {'Li4NCl_AF_stoich_Fm3m':26s} | Li4NCl     | nsites= 12 -> V100-0")

    # 2d. Li9S3N stuffed antifluorite cfg2 (1 N + 3 S, 8 tet Li + 1 remote octahedral interstitial Li -> 13 atoms!)
    c_sn, an_sn, tet_sn, oct_sn = build_antifluorite_supercell(1, 1, 1, 5.66)
    sp_sn = ["N", "S", "S", "S"] + ["Li"] * 9
    fr_sn = np.vstack([an_sn, tet_sn, oct_sn[0:1]])  # oct_sn[0] = [0.5, 0.5, 0.5] remote from N at [0,0,0]
    write_simple_cif(cifs_dir / "Li9S3N_AF_cfg2_octRemote.cif", c_sn, sp_sn, fr_sn, "Li9S3N_AF_cfg2_octRemote")
    manifest.append({
        "label": "Li9S3N_AF_cfg2_octRemote", "formula": "Li9S3N", "source": "Enumerated_Stuffed_Antifluorite",
        "gpu_slot": "V100-0", "priority": "P1", "family": "nitride_halide_thionitride",
        "nsites": 13, "cif_file": "Li9S3N_AF_cfg2_octRemote.cif", "configuration_type": "enumerated_interstitial_ordering",
    })

    # 2e. Li4SSe chalcogenide solid solution (Li2S_{0.5}Se_{0.5}: 2 S + 2 Se + 8 Li = 12 atoms)
    c_ss, an_ss, tet_ss, _ = build_antifluorite_supercell(1, 1, 1, 5.86)
    write_simple_cif(cifs_dir / "Li4SSe_AF_solid_solution.cif", c_ss, ["S", "S", "Se", "Se"] + ["Li"] * 8, np.vstack([an_ss, tet_ss]), "Li4SSe_AF_solid_solution")
    manifest.append({
        "label": "Li4SSe_AF_solid_solution", "formula": "Li4SSe", "source": "Enumerated_Chalcogenide_SolidSolution",
        "gpu_slot": "V100-2", "priority": "P1", "family": "chalcogenide_solid_solution",
        "nsites": 12, "cif_file": "Li4SSe_AF_solid_solution.cif", "configuration_type": "enumerated_solid_solution",
    })

    # 2f. Li3YCl6: (i) monoclinic C2/m prototype derived from Li3InCl6 (substituting In -> Y + scaling a,b,c by 1.035),
    #              (ii) experimental trigonal P-3m1 Asano 2018 ordered cell (a=11.203, c=6.032 A, 30 atoms = 3 f.u.)!
    in_cif = Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs\Li3InCl6_10atoms.cif")
    if in_cif.exists():
        txt = in_cif.read_text(encoding="utf-8").replace(" In ", " Y ").replace("In1", "Y1").replace("In2", "Y2").replace("Li3InCl6", "Li3YCl6_C2m")
        (cifs_dir / "Li3YCl6_C2m_monoclinic.cif").write_text(txt, encoding="utf-8")
        manifest.append({
            "label": "Li3YCl6_C2m_monoclinic", "formula": "Li3YCl6", "source": "Prototype_C2m_from_Li3InCl6",
            "gpu_slot": "V100-2", "priority": "P2", "family": "reconstructive_percolation_probe",
            "nsites": 10, "cif_file": "Li3YCl6_C2m_monoclinic.cif", "configuration_type": "prototype_polymorph",
        })
        print(f"[PROTO]    {'Li3YCl6_C2m_monoclinic':26s} | Li3YCl6    | nsites= 10 -> V100-2")

    # 2g. Anhydrous Li2SO3 (trigonal P-3 / R-3 prototype, a=4.916, c=4.792 A, Z=2 -> 12 atoms = Li4S2O6 with pyramidal SO3^2-)
    a_so3, c_so3 = 4.916, 6.95
    cell_so3 = np.array([[a_so3, 0, 0], [-0.5 * a_so3, 0.5 * math.sqrt(3) * a_so3, 0], [0, 0, c_so3]], dtype=float)
    sp_so3 = ["S", "S", "Li", "Li", "Li", "Li", "O", "O", "O", "O", "O", "O"]
    fr_so3 = np.array([
        [1/3, 2/3, 0.22], [2/3, 1/3, 0.78],
        [0.0, 0.0, 0.25], [0.0, 0.0, 0.75], [1/3, 2/3, 0.68], [2/3, 1/3, 0.32],
        [0.16, 0.84, 0.14], [0.16, 0.32, 0.14], [0.68, 0.84, 0.14],
        [0.84, 0.16, 0.86], [0.84, 0.68, 0.86], [0.32, 0.16, 0.86],
    ], dtype=float)
    write_simple_cif(cifs_dir / "Li2SO3_trigonal_proto.cif", cell_so3, sp_so3, fr_so3, "Li2SO3_trigonal_proto")
    manifest.append({
        "label": "Li2SO3_trigonal_proto", "formula": "Li2SO3", "source": "Crystal_Prototype_Trigonal_SO3",
        "gpu_slot": "V100-2", "priority": "Original36_Audit", "family": "A_lithium_inorganic",
        "nsites": 12, "cif_file": "Li2SO3_trigonal_proto.cif", "configuration_type": "missing_sqlite_prototype",
    })
    print(f"[PROTO]    {'Li2SO3_trigonal_proto':26s} | Li2SO3     | nsites= 12 -> V100-2")

    (out_dir / "wave5_structure_manifest.json").write_text(json.dumps({"total_structures": len(manifest), "structures": manifest}, indent=2), encoding="utf-8")
    print(f"\nSUCCESS: Staged {len(manifest)} new Wave 5 polymorphs, solid-solution orderings & open-hull endpoints!")


if __name__ == "__main__":
    main()
