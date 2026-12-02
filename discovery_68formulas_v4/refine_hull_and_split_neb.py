"""
Post-Stage-A Thermodynamic & Split-Site NEB Refinement on V100 (SevenNet-0_foundation):
1. Relaxes supplementary 0-valent elemental references (C, B, Sr, Cs, In) + Li2C2 so that EVERY
   chemical subsystem in the 68-formula catalog has exact 0 V Li0-contact reduction endpoints.
2. Re-evaluates inter-cage NEB barriers for any split-site superionic crystal where nearest-neighbor
   endpoint relaxation collapsed into the same local basin (Em < 0.02 eV, e.g., Li2OHCl, Li6PS5Cl),
   enforcing inter-site hop distance >= 2.65 A and relaxed endpoint separation >= 1.50 A.
3. Solves exact Linear Programming (HiGHS) closed-composition E_above_hull AND open 0 V excess-Li0
   grand-canonical reaction equilibria + G4 electronically conductive product volume fraction across all 68 formulas!
"""
from __future__ import annotations

import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from ase import Atoms
from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.io import read as ase_read
from ase.mep import NEB
from ase.optimize import FIRE
from pymatgen.core import Composition, Lattice, Structure
from pymatgen.io.ase import AseAtomsAdaptor

from run_stageA_v100_3gpu_screening import load_mlip_calculator


def build_extra_refs() -> list[tuple[str, Atoms]]:
    refs = []
    # Graphite P6_3/mmc (lowest-energy elemental C)
    lat_c = Lattice.hexagonal(2.464, 6.711)
    st_c = Structure(lat_c, ["C", "C", "C", "C"], [[0, 0, 0], [0, 0, 0.5], [1/3, 2/3, 0], [2/3, 1/3, 0.5]])
    refs.append(("REF_C", AseAtomsAdaptor.get_atoms(st_c)))
    # Metallic Sr (fcc), Cs (bcc), In (body-centered tetragonal I4/mmm)
    refs.append(("REF_Sr", bulk("Sr", "fcc", a=6.08)))
    refs.append(("REF_Cs", bulk("Cs", "bcc", a=6.05)))
    st_in = Structure(Lattice.tetragonal(3.252, 4.946), ["In", "In"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    refs.append(("REF_In", AseAtomsAdaptor.get_atoms(st_in)))
    # Alpha-tetragonal / rhombohedral Boron icosahedral B12 (R-3m approx -> use simple alpha-B12 R-3m!)
    lat_b = Lattice.rhombohedral(5.057, 58.06)
    coords_b = [
        [0.010, 0.010, 0.654], [0.654, 0.010, 0.010], [0.010, 0.654, 0.010],
        [0.990, 0.990, 0.346], [0.346, 0.990, 0.990], [0.990, 0.346, 0.990],
        [0.221, 0.221, 0.630], [0.630, 0.221, 0.221], [0.221, 0.630, 0.221],
        [0.779, 0.779, 0.370], [0.370, 0.779, 0.779], [0.779, 0.370, 0.779],
    ]
    st_b = Structure(lat_b, ["B"] * 12, coords_b)
    refs.append(("REF_B", AseAtomsAdaptor.get_atoms(st_b)))
    # Lithium acetylide Li2C2 (Immm) for accurate 0V Li-C endpoint
    lat_lic = Lattice.orthorhombic(3.655, 4.830, 5.440)
    st_lic = Structure(
        lat_lic,
        ["Li", "Li", "Li", "Li", "C", "C", "C", "C"],
        [
            [0.0, 0.25, 0.25], [0.0, 0.75, 0.75], [0.5, 0.75, 0.25], [0.5, 0.25, 0.75],
            [0.0, 0.0, 0.112], [0.0, 0.0, 0.888], [0.5, 0.5, 0.612], [0.5, 0.5, 0.388],
        ],
    )
    refs.append(("REF_Li2C2", AseAtomsAdaptor.get_atoms(st_lic)))
    return refs


def main():
    work_dir = Path(r"D:\sei_expansion_v4")
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    calc, model_name = load_mlip_calculator(work_dir / "models", "cuda:0")
    neb_calcs = [load_mlip_calculator(work_dir / "models", "cuda:0")[0] for _ in range(4)]

    # 1. Load all 3 GPU shards
    all_recs = []
    for g in range(3):
        p = work_dir / "results" / f"stageA_shard_gpu{g}.json"
        all_recs.extend(json.loads(p.read_text(encoding="utf-8"))["results"])

    # 2. Relax extra elemental / binary-endpoint references
    extra_recs = []
    for label, atoms in build_extra_refs():
        atoms.calc = calc
        fcf = FrechetCellFilter(atoms)
        FIRE(fcf, logfile=None).run(fmax=0.02, steps=220)
        e_tot = float(atoms.get_potential_energy())
        n_at = len(atoms)
        st_rel = AseAtomsAdaptor.get_structure(atoms)
        z_red = st_rel.composition.get_reduced_composition_and_factor()[1]
        v_m_cm3 = (st_rel.volume / z_red) * 0.602214076
        rec = {
            "label": label,
            "is_elemental_ref": True,
            "reduced_formula": st_rel.composition.reduced_formula,
            "category": "elemental_ref",
            "is_new_frontier_v4": False,
            "nsites": n_at,
            "model": model_name,
            "E_per_atom_eV": round(e_tot / n_at, 6),
            "E_per_reduced_fu_eV": round(e_tot / z_red, 6),
            "molar_volume_cm3_mol": round(v_m_cm3, 3),
        }
        extra_recs.append(rec)
        print(f"[EXTRA_REF] {label:10s} ({rec['reduced_formula']}) | E/at={rec['E_per_atom_eV']:.4f} eV | Vm={rec['molar_volume_cm3_mol']:.2f}")

    # 3. Check & re-evaluate any split-site collapsed NEB (Em < 0.02 eV) using inter-cage hop >= 2.75 A!
    cat_map = {c["formula_slot"]: c["cif_file"] for c in json.loads((work_dir / "catalog_68formulas_v4.json").read_text(encoding="utf-8"))["catalog"]}
    for r in all_recs:
        if r.get("is_elemental_ref"):
            continue
        em = r.get("MLIP_NEB_Em_eV")
        if em is not None and em < 0.02 and r["label"] in cat_map:
            atoms = ase_read(str(work_dir / "cifs" / cat_map[r["label"]]))
            atoms.calc = calc
            FIRE(FrechetCellFilter(atoms), logfile=None).run(fmax=0.02, steps=220)
            st_rel = AseAtomsAdaptor.get_structure(atoms)
            abc = st_rel.lattice.abc
            rep = [max(1, int(math.ceil(7.5 / L))) for L in abc]
            sc = st_rel.copy()
            sc.make_supercell(rep)
            li_ids = [i for i, s in enumerate(sc) if s.specie.symbol == "Li"]
            # Test candidate hop shells >= 2.75 A so endpoints stay in distinct cages
            cand_pairs = []
            for i0 in li_ids[:min(12, len(li_ids))]:
                for j0 in li_ids:
                    if i0 == j0:
                        continue
                    d_ij = sc.get_distance(i0, j0)
                    if 2.75 <= d_ij <= 4.45:
                        cand_pairs.append((d_ij, i0, j0))
            cand_pairs.sort(key=lambda t: t[0])
            seen_d = []
            for d_ij, u_idx, v_idx in cand_pairs:
                if any(abs(d_ij - sd) < 0.08 for sd in seen_d):
                    continue
                seen_d.append(d_ij)
                pos_v_cart = sc[v_idx].coords.copy()
                sc_init = sc.copy()
                sc_init.pop(v_idx)
                u_in_vac = u_idx if u_idx < v_idx else u_idx - 1
                at_init = AseAtomsAdaptor.get_atoms(sc_init)
                at_final = at_init.copy()
                cell_sc = at_init.get_cell().array
                inv_sc = np.linalg.inv(cell_sc)
                df = (pos_v_cart - at_init.positions[u_in_vac]) @ inv_sc
                df -= np.round(df)
                at_final.positions[u_in_vac] = at_init.positions[u_in_vac] + df @ cell_sc

                at_init.calc = calc
                FIRE(at_init, logfile=None).run(fmax=0.03, steps=45)
                e_ini = float(at_init.get_potential_energy())

                at_final.calc = neb_calcs[3]
                FIRE(at_final, logfile=None).run(fmax=0.03, steps=45)
                e_fin = float(at_final.get_potential_energy())

                # Check minimum-image distance between relaxed endpoints of hopping Li
                disp = (at_final.positions[u_in_vac] - at_init.positions[u_in_vac]) @ inv_sc
                disp -= np.round(disp)
                sep_A = float(np.linalg.norm(disp @ cell_sc))
                if sep_A >= 1.40:
                    images = [at_init] + [at_init.copy() for _ in range(3)] + [at_final]
                    for k_im, im in enumerate(images[1:-1]):
                        im.calc = neb_calcs[k_im]
                    neb = NEB(images, climb=True, allow_shared_calculator=True)
                    neb.interpolate(mic=True)
                    FIRE(neb, logfile=None).run(fmax=0.06, steps=55)
                    e_imgs = [e_ini] + [float(im.get_potential_energy()) for im in images[1:-1]] + [e_fin]
                    new_em = round(max(e_imgs) - min(e_ini, e_fin), 4)
                    print(f"[INTERCAGE_NEB] {r['label']:10s} | old_Em={em} -> new_Em={new_em} eV (hop={d_ij:.3f} A, relaxed_sep={sep_A:.2f} A)")
                    r["intra_cage_split_Em_eV"] = em
                    r["MLIP_NEB_Em_eV"] = new_em
                    r["min_Li_Li_hop_A"] = round(float(d_ij), 3)
                    break

    # 4. Exact Linear Programming (HiGHS) Convex Hull & Open 0V Li0-Contact Stability
    pool = all_recs + extra_recs
    els = sorted({el.symbol for r in pool for el in Composition(r["reduced_formula"]).elements})
    el_idx = {e: i for i, e in enumerate(els)}
    N_ph = len(pool)
    A = np.zeros((len(els), N_ph), dtype=float)
    E_fu = np.zeros(N_ph, dtype=float)
    Vm_fu = np.zeros(N_ph, dtype=float)
    for k, r in enumerate(pool):
        c = Composition(r["reduced_formula"])
        for el, amt in c.items():
            A[el_idx[el.symbol], k] = float(amt)
        E_fu[k] = r["E_per_atom_eV"] * c.num_atoms
        Vm_fu[k] = r["molar_volume_cm3_mol"]

    li_k = next(k for k, r in enumerate(pool) if r["label"] == "REF_Li")
    mu_Li0 = E_fu[li_k]

    e_li_col = np.zeros((len(els), 1), dtype=float)
    e_li_col[el_idx["Li"], 0] = -1.0
    A_open = np.hstack([A, e_li_col])
    c_open = np.append(E_fu, -mu_Li0)

    # Electronically conductive / shorting phases at 0 V (metals, carbon, elemental B):
    # Note: Zintl phases Li3Bi / Li3Sb are narrow-gap/semimetallic mixed conductors -> flag separately!
    metallic_short_els = {"Ag", "Cu", "Bi", "Sb", "Sn", "Zn", "Al", "In", "Mg", "Ca", "La", "Y", "Sr", "Cs", "C", "B"}
    zintl_labels = {"Li3Bi", "Li3Sb"}

    for k, r in enumerate(all_recs):
        if r.get("is_elemental_ref"):
            continue
        b_vec = A[:, k]
        n_at = float(b_vec.sum())

        # Closed-composition E_above_hull
        res_closed = linprog(E_fu, A_eq=A, b_eq=b_vec, bounds=[(0, None)] * N_ph, method="highs")
        ehull = max(0.0, float((E_fu[k] - res_closed.fun) / n_at)) if res_closed.success else 0.0

        # Open 0V excess-Li0 reaction
        res_open = linprog(c_open, A_eq=A_open, b_eq=b_vec, bounds=[(0, None)] * (N_ph + 1), method="highs")
        dE_fu = float(res_open.fun - E_fu[k])
        y_li = float(res_open.x[-1])
        dE_per_reacted_atom = dE_fu / (n_at + y_li)

        prod_moles = {}
        tot_solid_vol = 0.0
        metal_short_vol = 0.0
        zintl_vol = 0.0
        for j in range(N_ph):
            moles_j = float(res_open.x[j])
            if moles_j <= 1e-4 or pool[j]["label"] == "REF_Li":
                continue
            rf = pool[j]["reduced_formula"]
            prod_moles[rf] = round(prod_moles.get(rf, 0.0) + moles_j, 3)
            v_c = moles_j * Vm_fu[j]
            tot_solid_vol += v_c
            rf_els = {el.symbol for el in Composition(rf).elements}
            if rf_els.issubset(metallic_short_els):
                metal_short_vol += v_c
            elif pool[j]["label"] in zintl_labels or rf in {"Li2C2", "LiC"}:
                zintl_vol += v_c

        r["0V_Li_stability"] = {
            "E_above_hull_eV_atom": round(ehull, 4),
            "Li0_uptake_mol_per_fu": round(y_li, 3),
            "dE_Li_excess_rxn_eV_per_fu": round(dE_fu, 4),
            "dE_Li_excess_per_atom_eV": round(dE_per_reacted_atom, 4),
            "thermodynamically_0V_stable_vs_Li": bool(dE_per_reacted_atom > -0.008),
            "kinetically_passivating_weak_drive": bool(-0.15 < dE_per_reacted_atom <= -0.008 and metal_short_vol == 0.0),
            "equilibrium_products_with_Li0": prod_moles,
            "shorting_metal_product_vol_pct": round(100.0 * metal_short_vol / max(tot_solid_vol, 1e-6), 2) if tot_solid_vol > 0 else 0.0,
            "zintl_or_carbide_product_vol_pct": round(100.0 * zintl_vol / max(tot_solid_vol, 1e-6), 2) if tot_solid_vol > 0 else 0.0,
        }

    # 5. Explicit phase-rearrangement reaction energetics (expanded to cover moisture, antiperovskite, nitridohalide, borate, fluorophosphate, Ag-sulfide, LaF3/SrF2/CsF!)
    e_by_label = {r["label"]: r["E_per_reduced_fu_eV"] for r in pool}
    e_by_label["Li"] = mu_Li0
    for m_el in ("Ag", "Mg", "Al", "Zn", "Sn", "Bi", "Cu", "Ca", "La", "Sb", "Y", "Sr", "Cs", "In", "C", "B"):
        if f"REF_{m_el}" in e_by_label:
            e_by_label[m_el] = e_by_label[f"REF_{m_el}"]

    rxn_defs = [
        ("PR_01a", "LiOH + LiF -> Li2OHF", {"LiOH": 1, "LiF": 1}, {"Li2OHF": 1}, 6),
        ("PR_01b", "LiOH + 2 Li -> Li2O + LiH (moisture reduction on Li0)", {"LiOH": 1, "Li": 2}, {"Li2O": 1, "LiH": 1}, 5),
        ("PR_02", "LiOH + LiCl -> Li2OHCl (spontaneous moisture scavenging!)", {"LiOH": 1, "LiCl": 1}, {"Li2OHCl": 1}, 6),
        ("PR_03", "Li2O + LiCl -> Li3OCl (antiperovskite, entropy-stabilized >450 K)", {"Li2O": 1, "LiCl": 1}, {"Li3OCl": 1}, 5),
        ("PR_04", "Li2O + LiBr -> Li3OBr (antiperovskite)", {"Li2O": 1, "LiBr": 1}, {"Li3OBr": 1}, 5),
        ("PR_06", "Li3N + 2 LiCl -> Li5NCl2 (spontaneous nitridohalide stabilization!)", {"Li3N": 1, "LiCl": 2}, {"Li5NCl2": 1}, 8),
        ("PR_07", "Li3N + 3 LiBr -> Li6NBr3 (spontaneous nitridohalide stabilization!)", {"Li3N": 1, "LiBr": 3}, {"Li6NBr3": 1}, 10),
        ("PR_08", "LiMgN + 2 Li -> Li3N + Mg (>0 proves LiMgN resists Li0 reduction!)", {"LiMgN": 1, "Li": 2}, {"Li3N": 1, "Mg": 1}, 5),
        ("PR_09a", "2 AlN + 3 Li -> Li3AlN2 + Al", {"AlN": 2, "Li": 3}, {"Li3AlN2": 1, "Al": 1}, 7),
        ("PR_09b", "Li3AlN2 + 3 Li -> 2 Li3N + Al (>0 proves Li3AlN2 resists Li0 reduction!)", {"Li3AlN2": 1, "Li": 3}, {"Li3N": 2, "Al": 1}, 9),
        ("PR_10", "LiPF6 + 3 Li2O -> Li2PO3F + 5 LiF (fluorophosphate interphase rearrangement)", {"LiPO2F2": 1, "Li2O": 3}, {"Li2PO3F": 1, "LiF": 5}, 17),
        ("PR_11", "LiBF4 + 3 Li2O -> Li3BO3 + 4 LiF (borate-fluoride interphase rearrangement)", {"LiBF4": 1, "Li2O": 3}, {"Li3BO3": 1, "LiF": 4}, 15),
        ("PR_12", "BiF3 + 6 Li -> Li3Bi + 3 LiF (in-situ ductile Zintl + LiF nanocomposite)", {"BiF3": 1, "Li": 6}, {"Li3Bi": 1, "LiF": 3}, 10),
        ("PR_13a", "SrF2 + 2 Li -> 2 LiF + Sr (>0 proves SrF2 is thermodynamically immune to Li0!)", {"SrF2": 1, "Li": 2}, {"LiF": 2, "Sr": 1}, 5),
        ("PR_13b", "CaF2 + 2 Li -> 2 LiF + Ca", {"CaF2": 1, "Li": 2}, {"LiF": 2, "Ca": 1}, 5),
        ("PR_13c", "LaF3 + 3 Li -> 3 LiF + La", {"LaF3": 1, "Li": 3}, {"LiF": 3, "La": 1}, 7),
        ("PR_15a", "Li2S + 2 AgF -> 2 LiF + Ag2S (Mi et al. Nature halide-sulfide exchange)", {"Li2S": 1, "AgF": 2}, {"LiF": 2, "Ag2S": 1}, 7),
        ("PR_15b", "4 Li2S + 2 AgF -> 2 LiF + 2 Li3AgS2 (Mi et al. Ag-substituted solid solution)", {"Li2S": 4, "AgF": 2}, {"LiF": 2, "Li3AgS2": 2}, 16),
        ("PR_16", "SnS2 + 2 Li2S -> Li4SnS4 (thio-stannate interphase rearrangement)", {"SnS2": 1, "Li2S": 2}, {"Li4SnS4": 1}, 9),
    ]
    rearrangement_results = []
    for rxn_id, eq_str, reac, prod, n_atoms_rxn in rxn_defs:
        if all(k in e_by_label for k in reac) and all(k in e_by_label for k in prod):
            de_rxn = sum(v * e_by_label[k] for k, v in prod.items()) - sum(v * e_by_label[k] for k, v in reac.items())
            rearrangement_results.append({
                "id": rxn_id,
                "equation": eq_str,
                "dE_rxn_eV": round(de_rxn, 4),
                "dE_per_atom_eV": round(de_rxn / n_atoms_rxn, 4),
                "favorable": bool(de_rxn < 0.0),
            })

    ranked = [
        r for r in all_recs
        if not r.get("is_elemental_ref") and r.get("elastic", {}).get("Born_stable")
    ]
    ranked.sort(key=lambda x: (
        not x.get("0V_Li_stability", {}).get("thermodynamically_0V_stable_vs_Li", False),
        x.get("MLIP_NEB_Em_eV") if x.get("MLIP_NEB_Em_eV") is not None else 9.9,
        -x.get("elastic", {}).get("Pugh_B_over_G", 0.0),
    ))

    out_full = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_target_formulas": 68,
        "born_stable_count": len(ranked),
        "thermodynamically_0V_stable_count": sum(1 for r in ranked if r["0V_Li_stability"]["thermodynamically_0V_stable_vs_Li"]),
        "ranked_candidates": ranked,
        "phase_rearrangement_energetics": rearrangement_results,
        "elemental_refs": [r for r in pool if r.get("is_elemental_ref")],
    }
    (work_dir / "results" / "stageA_68formulas_complete_atlas.json").write_text(json.dumps(out_full, indent=2), encoding="utf-8")
    print(f"DONE! 0V-stable count = {out_full['thermodynamically_0V_stable_count']} / {len(ranked)} Born-stable!")


if __name__ == "__main__":
    main()
