"""
Stage-A Parallel 3-GPU (Tesla V100) Universal SEI Crystal & Phase-Rearrangement Screening Engine (V4).
Evaluates all 68 target SEI crystal formulas + 12 elemental metal references across cuda:0, cuda:1, cuda:2:
  1. Variable-cell + internal-ion relaxation (FrechetCellFilter + FIRE) -> V_m (cm^3/mol) & E_tot (eV/atom)
  2. Relaxed-ion 6x6 finite-strain elastic stiffness tensor C_ij -> E_VRH, B_VRH, G_VRH, Pugh B/G, E_min, E_max, A^U, Born stability
  3. Exact integer HNF 3D Li+ hopping percolation rank (r_HNF in {0,1,2,3}) + supercell vacancy NEB saddle barrier E_m (eV)
  4. Post-merge Grand-Canonical 0V Li-contact phase diagram, conductive metal product vol% (G4), & 16 phase-rearrangement reactions!
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def hnf_rank_3d(struct, max_hop_A: float = 3.85) -> int:
    """Exact periodic quotient-graph winding rank in {0, 1, 2, 3} for Li sublattice."""
    li_indices = [i for i, s in enumerate(struct) if s.specie.symbol == "Li"]
    if not li_indices:
        return 0
    li_sub = struct.copy()
    li_sub.remove_species([el.symbol for el in struct.composition.elements if el.symbol != "Li"])
    n_li = len(li_sub)
    adj = [[] for _ in range(n_li)]
    all_nbs = li_sub.get_all_neighbors(r=max_hop_A)
    for u in range(n_li):
        for nb in all_nbs[u]:
            v = nb.index
            img = tuple(int(round(x)) for x in nb.image)
            if u == v and img == (0, 0, 0):
                continue
            if nb.nn_distance >= 1.65:
                adj[u].append((v, np.array(img, dtype=int)))

    best_rank = 0
    visited = [False] * n_li
    potential = [np.zeros(3, dtype=int) for _ in range(n_li)]
    for root in range(n_li):
        if visited[root]:
            continue
        visited[root] = True
        stack = [root]
        cycles = []
        while stack:
            u = stack.pop()
            for v, img in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    potential[v] = potential[u] + img
                    stack.append(v)
                else:
                    cyc = potential[u] + img - potential[v]
                    if np.any(cyc != 0):
                        cycles.append(cyc)
        if cycles:
            rk = int(np.linalg.matrix_rank(np.array(cycles, dtype=float), tol=1e-5))
            best_rank = max(best_rank, rk)
    return best_rank


def elastic_metrics_from_cij(C: np.ndarray) -> dict:
    C_sym = 0.5 * (C + C.T)
    eigs = np.linalg.eigvalsh(C_sym)
    min_eig = float(eigs.min())
    born_stable = bool(min_eig > 0.2)
    B_V = float(((C_sym[0, 0] + C_sym[1, 1] + C_sym[2, 2]) + 2.0 * (C_sym[0, 1] + C_sym[1, 2] + C_sym[0, 2])) / 9.0)
    G_V = float(((C_sym[0, 0] + C_sym[1, 1] + C_sym[2, 2]) - (C_sym[0, 1] + C_sym[1, 2] + C_sym[0, 2]) + 3.0 * (C_sym[3, 3] + C_sym[4, 4] + C_sym[5, 5])) / 15.0)
    try:
        S = np.linalg.inv(C_sym)
        B_R = float(1.0 / ((S[0, 0] + S[1, 1] + S[2, 2]) + 2.0 * (S[0, 1] + S[1, 2] + S[0, 2])))
        G_R = float(15.0 / (4.0 * (S[0, 0] + S[1, 1] + S[2, 2]) - 4.0 * (S[0, 1] + S[1, 2] + S[0, 2]) + 3.0 * (S[3, 3] + S[4, 4] + S[5, 5])))
        th, ph = np.meshgrid(np.linspace(0, np.pi, 40), np.linspace(0, 2 * np.pi, 60), indexing="ij")
        ux, uy, uz = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)
        q = np.stack([ux * ux, uy * uy, uz * uz, uy * uz, ux * uz, ux * uy], axis=-1)
        E_dir = 1.0 / np.einsum("...i,ij,...j->...", q, S, q)
        e_min, e_max = float(E_dir.min()), float(E_dir.max())
    except Exception:
        B_R, G_R = max(B_V, 1.0), max(G_V, 1.0)
        e_min, e_max = 0.0, 0.0

    B_H = 0.5 * (B_V + max(B_R, 0.1)) if B_R > 0 else B_V
    G_H = 0.5 * (G_V + max(G_R, 0.1)) if G_R > 0 else G_V
    E_H = 9.0 * B_H * G_H / max(3.0 * B_H + G_H, 1e-6)
    b_over_g = float(B_H / max(G_H, 0.1))
    a_u = float(max(0.0, 5.0 * (G_V / max(G_R, 0.5)) + (B_V / max(B_R, 0.5)) - 6.0)) if (G_R > 0.5 and B_R > 0.5) else 99.0
    return {
        "Cij_GPa": np.round(C_sym, 3).tolist(),
        "Born_stable": born_stable,
        "min_eigenvalue_GPa": round(min_eig, 3),
        "B_VRH_GPa": round(B_H, 2),
        "G_VRH_GPa": round(G_H, 2),
        "E_VRH_GPa": round(E_H, 2),
        "Pugh_B_over_G": round(b_over_g, 3),
        "is_ductile_Pugh_gt_1p75": bool(b_over_g > 1.75),
        "E_min_GPa": round(e_min, 2),
        "E_max_GPa": round(e_max, 2),
        "A_U": round(a_u, 3),
    }


def load_mlip_calculator(models_dir: Path, device_str: str):
    """Load SevenNet-0 foundation model if weights present, else SevenNet pretrained / CHGNet on GPU."""
    import torch
    # Ensure PyTorch 2.6+ allows SevenNet checkpoint loading if needed
    os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")
    f_pth = models_dir / "foundation.pth"
    if f_pth.exists():
        try:
            from sevenn.calculator import SevenNetCalculator
            return SevenNetCalculator(model=str(f_pth), device=device_str), "SevenNet-0_foundation"
        except Exception as exc:
            print(f"[load_mlip_calculator] foundation.pth fallback ({exc}), trying 7net-0...", flush=True)
    try:
        from sevenn.calculator import SevenNetCalculator
        return SevenNetCalculator(model="7net-0", device=device_str), "SevenNet-0_pretrained"
    except Exception:
        from chgnet.model.model import CHGNet
        from chgnet.model.dynamics import CHGNetCalculator
        chg = CHGNet.load()
        return CHGNetCalculator(model=chg, use_device=device_str), "CHGNet_0.3.0"


def worker_gpu(gpu_id: int, items: list[dict], work_dir: Path):
    os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu_id)
    import torch
    from ase.io import read as ase_read
    from ase.filters import FrechetCellFilter
    from ase.optimize import FIRE
    try:
        from ase.mep import NEB
    except ImportError:
        from ase.neb import NEB
    from pymatgen.io.ase import AseAtomsAdaptor

    torch.set_num_threads(4)
    calc, model_name = load_mlip_calculator(work_dir / "models", "cuda:0")
    neb_calcs = [load_mlip_calculator(work_dir / "models", "cuda:0")[0] for _ in range(4)]
    out_path = work_dir / "results" / f"stageA_shard_gpu{gpu_id}.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cached_ok = {}
    if out_path.exists():
        try:
            prev = json.loads(out_path.read_text(encoding="utf-8")).get("results", [])
            for pr in prev:
                if "error" not in pr and "label" in pr:
                    cached_ok[pr["label"]] = pr
        except Exception:
            pass
    results = []

    voigt_strains = [
        (0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0),
        (1, 2, 0.5), (0, 2, 0.5), (0, 1, 0.5),
    ]
    delta = 0.01  # 1% finite engineering strain
    EV_A3_TO_GPA = 160.21766208

    for idx, entry in enumerate(items):
        t0 = time.time()
        cif_p = work_dir / "cifs" / entry["cif_file"]
        label = entry.get("formula_slot") or f"REF_{entry['element']}"
        is_ref = "element" in entry
        if label in cached_ok:
            results.append(cached_ok[label])
            print(f"[GPU {gpu_id}] ({idx+1}/{len(items)}) {label:12s} | CACHED_OK", flush=True)
            continue
        try:
            atoms = ase_read(str(cif_p))
            atoms.calc = calc
            fcf = FrechetCellFilter(atoms)
            FIRE(fcf, logfile=None).run(fmax=0.02, steps=220)
            e_tot = float(atoms.get_potential_energy())
            n_at = len(atoms)
            e_pa = e_tot / n_at
            st_rel = AseAtomsAdaptor.get_structure(atoms)
            z_red = st_rel.composition.get_reduced_composition_and_factor()[1]
            v_m_cm3 = (st_rel.volume / z_red) * 0.602214076

            rec = {
                "label": label,
                "is_elemental_ref": is_ref,
                "reduced_formula": st_rel.composition.reduced_formula,
                "category": entry.get("category", "elemental_ref"),
                "is_new_frontier_v4": entry.get("is_new_frontier_v4", False),
                "nsites": n_at,
                "model": model_name,
                "E_per_atom_eV": round(e_pa, 6),
                "E_per_reduced_fu_eV": round(e_tot / z_red, 6),
                "molar_volume_cm3_mol": round(v_m_cm3, 3),
            }

            if not is_ref:
                # 1. 6x6 Relaxed-Ion Elastic Stiffness Tensor C_ij
                base_cell = atoms.get_cell().array.copy()
                C = np.zeros((6, 6), dtype=float)
                for comp_j, (a, b, fac) in enumerate(voigt_strains):
                    s_plus_minus = []
                    for sign in (-1.0, 1.0):
                        eps = np.eye(3)
                        if a == b:
                            eps[a, a] += sign * delta
                        else:
                            eps[a, b] += sign * delta * fac
                            eps[b, a] += sign * delta * fac
                        strained = atoms.copy()
                        strained.set_cell(base_cell @ eps, scale_atoms=True)
                        strained.calc = calc
                        FIRE(strained, logfile=None).run(fmax=0.025, steps=60)
                        sig_v = strained.get_stress(voigt=True) * EV_A3_TO_GPA
                        s_plus_minus.append(sig_v)
                    C[:, comp_j] = (s_plus_minus[1] - s_plus_minus[0]) / (2.0 * delta)
                rec["elastic"] = elastic_metrics_from_cij(C)

                # 2. HNF 3D Percolation Rank + Supercell Single-Vacancy NEB Saddle Barrier (for Li-bearing phases)
                rk_385 = hnf_rank_3d(st_rel, max_hop_A=3.85)
                rk_430 = hnf_rank_3d(st_rel, max_hop_A=4.30)
                rec["HNF_rank_3p85A"] = rk_385
                rec["HNF_rank_4p30A"] = rk_430

                neb_em = None
                hop_dist = None
                neb_note = None
                if "Li" in [s.specie.symbol for s in st_rel]:
                    try:
                        abc = st_rel.lattice.abc
                        rep = [max(1, int(math.ceil(7.2 / L))) for L in abc]
                        sc = st_rel.copy()
                        sc.make_supercell(rep)
                        if len(sc) <= 180:
                            li_ids = [i for i, s in enumerate(sc) if s.specie.symbol == "Li"]
                            best_pair = None
                            best_d = 999.0
                            for i0 in li_ids[:min(8, len(li_ids))]:
                                for j0 in li_ids:
                                    if i0 == j0:
                                        continue
                                    d_ij = sc.get_distance(i0, j0)
                                    if 2.05 <= d_ij < best_d:
                                        best_d = d_ij
                                        best_pair = (i0, j0)
                            if best_pair is not None and best_d <= 4.35:
                                u_idx, v_idx = best_pair
                                hop_dist = round(float(best_d), 3)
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

                                images = [at_init] + [at_init.copy() for _ in range(3)] + [at_final]
                                for k_im, im in enumerate(images[1:-1]):
                                    im.calc = neb_calcs[k_im]
                                neb = NEB(images, climb=True, allow_shared_calculator=True)
                                neb.interpolate(mic=True)
                                FIRE(neb, logfile=None).run(fmax=0.06, steps=55)
                                e_imgs = [e_ini] + [float(im.get_potential_energy()) for im in images[1:-1]] + [e_fin]
                                neb_em = round(max(e_imgs) - min(e_ini, e_fin), 4)
                    except Exception as neb_exc:
                        neb_note = str(neb_exc)

                rec["MLIP_NEB_Em_eV"] = neb_em
                rec["min_Li_Li_hop_A"] = hop_dist
                if neb_note:
                    rec["neb_warning"] = neb_note

            rec["elapsed_s"] = round(time.time() - t0, 2)
            results.append(rec)
            out_path.write_text(json.dumps({"gpu": gpu_id, "completed": len(results), "total": len(items), "results": results}, indent=2), encoding="utf-8")
            print(f"[GPU {gpu_id}] ({idx+1}/{len(items)}) {label:12s} | E={e_pa:.3f} | B/G={rec.get('elastic',{}).get('Pugh_B_over_G','-')} | Em={rec.get('MLIP_NEB_Em_eV','-')} ({rec['elapsed_s']}s)", flush=True)
        except Exception as exc:
            results.append({"label": label, "error": str(exc)})
            out_path.write_text(json.dumps({"gpu": gpu_id, "completed": len(results), "total": len(items), "results": results}, indent=2), encoding="utf-8")
            print(f"[GPU {gpu_id}] ERROR on {label}: {exc}", flush=True)


def analyze_hull_and_rearrangements(work_dir: Path):
    """Combine all 3 GPU shards, compute 0V Li-contact hull, conductive metal vol%, and phase-rearrangement dE!"""
    from pymatgen.core import Composition
    from pymatgen.entries.computed_entries import ComputedEntry
    from pymatgen.analysis.phase_diagram import PhaseDiagram

    all_recs = []
    for g in range(3):
        p = work_dir / "results" / f"stageA_shard_gpu{g}.json"
        if p.exists():
            all_recs.extend(json.loads(p.read_text(encoding="utf-8"))["results"])

    valid = [r for r in all_recs if "error" not in r]
    # Build ComputedEntries per chemical system
    entries = []
    vol_by_red = {}
    for r in valid:
        comp = Composition(r["reduced_formula"])
        e_tot = r["E_per_atom_eV"] * comp.num_atoms
        entries.append(ComputedEntry(comp, e_tot, entry_id=r["label"]))
        vol_by_red[comp.reduced_formula] = r["molar_volume_cm3_mol"]

    li_entry = next(e for e in entries if e.composition.reduced_formula == "Li")
    mu_Li0 = li_entry.energy_per_atom

    shorting_metals = {"Ag", "Cu", "Bi", "Sb", "Sn", "Zn", "Al", "In"}

    for r in valid:
        if r.get("is_elemental_ref"):
            continue
        comp = Composition(r["reduced_formula"])
        els = {el.symbol for el in comp.elements} | {"Li"}
        sub_entries = [e for e in entries if {el.symbol for el in e.composition.elements}.issubset(els)]
        try:
            pd = PhaseDiagram(sub_entries)
            my_e = next(e for e in sub_entries if e.entry_id == r["label"])
            ehull = float(pd.get_e_above_hull(my_e))

            # Equilibrate 1 mol reduced formula with excess Li0 (e.g., + 20 Li -> subtract residual Li0!)
            mix_comp = comp + Composition("Li20")
            decomp = pd.get_decomposition(mix_comp)
            e_prod = sum(frac * mix_comp.num_atoms * ent.energy_per_atom for ent, frac in decomp.items())
            # Energy of reactants = E(phase) + 20 * mu_Li0
            dE_li_rxn_fu = e_prod - (my_e.energy + 20.0 * mu_Li0)

            # Calculate non-Li0 solid product breakdown & electronically shorting metal vol%!
            prod_moles = {}
            tot_solid_vol = 0.0
            metal_short_vol = 0.0
            for ent, at_frac in decomp.items():
                rf = ent.composition.reduced_formula
                if rf == "Li":
                    continue
                moles_fu = (at_frac * mix_comp.num_atoms) / ent.composition.num_atoms
                prod_moles[rf] = round(moles_fu, 3)
                vm = vol_by_red.get(rf, 12.0)
                v_contrib = moles_fu * vm
                tot_solid_vol += v_contrib
                # Pure metal or Zintl intermetallic check
                rf_els = {el.symbol for el in ent.composition.elements}
                if rf_els.issubset(shorting_metals) or (len(rf_els) == 2 and "Li" in rf_els and bool(rf_els & {"Ag", "Cu", "Zn", "Al"})):
                    metal_short_vol += v_contrib

            r["0V_Li_stability"] = {
                "E_above_hull_eV_atom": round(ehull, 4),
                "dE_Li_excess_rxn_eV_per_fu": round(dE_li_rxn_fu, 4),
                "thermodynamically_0V_stable_vs_Li": bool(dE_li_rxn_fu > -0.05),
                "equilibrium_products_with_Li0": prod_moles,
                "shorting_metal_product_vol_pct": round(100.0 * metal_short_vol / max(tot_solid_vol, 1e-6), 2) if tot_solid_vol > 0 else 0.0,
            }
        except Exception as exc:
            r["0V_Li_stability"] = {"error": str(exc)}

    # Rank innovative XSEI candidates: Born stable, 0V stable OR <10% shorting metal, ranked by ductility (B/G) & low Em!
    ranked = [
        r for r in valid
        if not r.get("is_elemental_ref") and r.get("elastic", {}).get("Born_stable")
    ]
    ranked.sort(key=lambda x: (
        not x.get("0V_Li_stability", {}).get("thermodynamically_0V_stable_vs_Li", False),
        x.get("MLIP_NEB_Em_eV") if x.get("MLIP_NEB_Em_eV") is not None else 9.9,
        -x.get("elastic", {}).get("Pugh_B_over_G", 0.0),
    ))

    # Explicit solid-state & Li-contact phase-rearrangement reaction energetics (using E_per_reduced_fu_eV)
    e_by_label = {r["label"]: r["E_per_reduced_fu_eV"] for r in valid}
    e_by_label["Li"] = e_by_label.get("REF_Li", mu_Li0)
    for m_el in ("Ag", "Mg", "Al", "Zn", "Sn", "Bi", "Cu", "Ca", "La", "Sb", "Y"):
        if f"REF_{m_el}" in e_by_label:
            e_by_label[m_el] = e_by_label[f"REF_{m_el}"]

    rxn_defs = [
        ("PR_01", "LiOH + LiF -> Li2OHF", {"LiOH": 1, "LiF": 1}, {"Li2OHF": 1}, 6),
        ("PR_02", "LiOH + LiCl -> Li2OHCl", {"LiOH": 1, "LiCl": 1}, {"Li2OHCl": 1}, 6),
        ("PR_03", "Li2O + LiCl -> Li3OCl", {"Li2O": 1, "LiCl": 1}, {"Li3OCl": 1}, 5),
        ("PR_04", "Li2O + LiBr -> Li3OBr", {"Li2O": 1, "LiBr": 1}, {"Li3OBr": 1}, 5),
        ("PR_06", "Li3N + 2 LiCl -> Li5NCl2", {"Li3N": 1, "LiCl": 2}, {"Li5NCl2": 1}, 8),
        ("PR_07", "Li3N + 3 LiBr -> Li6NBr3", {"Li3N": 1, "LiBr": 3}, {"Li6NBr3": 1}, 10),
        ("PR_08_comp", "LiMgN + 2 Li -> Li3N + Mg", {"LiMgN": 1, "Li": 2}, {"Li3N": 1, "Mg": 1}, 5),
        ("PR_09a", "2 AlN + 3 Li -> Li3AlN2 + Al", {"AlN": 2, "Li": 3}, {"Li3AlN2": 1, "Al": 1}, 7),
        ("PR_09b", "Li3AlN2 + 3 Li -> 2 Li3N + Al", {"Li3AlN2": 1, "Li": 3}, {"Li3N": 2, "Al": 1}, 9),
        ("PR_10_solid", "LiPO2F2(LiPF6) + 3 Li2O -> Li2PO3F + 5 LiF", {"LiPO2F2": 1, "Li2O": 3}, {"Li2PO3F": 1, "LiF": 5}, 17),
        ("PR_11_solid", "LiBF4 + 3 Li2O -> Li3BO3 + 4 LiF", {"LiBF4": 1, "Li2O": 3}, {"Li3BO3": 1, "LiF": 4}, 15),
        ("PR_12", "BiF3 + 6 Li -> Li3Bi + 3 LiF", {"BiF3": 1, "Li": 6}, {"Li3Bi": 1, "LiF": 3}, 10),
        ("PR_13_check", "LaF3 + 3 Li -> 3 LiF + La (non-reducibility check: >0 means LaF3 resists Li0!)", {"LaF3": 1, "Li": 3}, {"LiF": 3, "La": 1}, 7),
        ("PR_13b_CaF2", "CaF2 + 2 Li -> 2 LiF + Ca (non-reducibility check)", {"CaF2": 1, "Li": 2}, {"LiF": 2, "Ca": 1}, 5),
        ("PR_13c_SrF2", "SrF2 vs LiF check (Li3PO4 + Li2S -> Li3PO3S + Li2O)", {"Li3PO4": 1, "Li2S": 1}, {"Li3PO3S": 1, "Li2O": 1}, 11),
        ("PR_15a", "Li2S + 2 AgF -> 2 LiF + Ag2S (Mi et al. exchange)", {"Li2S": 1, "AgF": 2}, {"LiF": 2, "Ag2S": 1}, 7),
        ("PR_15b", "3 Li2S + Ag2S -> 2 Li3AgS2 (solid-solution ordering)", {"Li2S": 3, "Ag2S": 1}, {"Li3AgS2": 2}, 12),
        ("PR_15c", "2 Li2S + AgF -> LiF + Li3AgS2 + Ag", {"Li2S": 2, "AgF": 1}, {"LiF": 1, "Li3AgS2": 1, "Ag": 0}, 8),
        ("PR_16_Sn", "SnF2 + 2 Li2S + 2 Li -> 2 LiF + Sn + 2 Li2S (vs Li4SnS4 + 2 LiF)", {"SnF2": 1, "Li2S": 4}, {"Li4SnS4": 1, "LiF": 2, "Li": 2}, 15),
    ]
    rearrangement_results = []
    for rxn_id, eq_str, reac, prod, n_atoms_rxn in rxn_defs:
        if rxn_id == "PR_15c":
            # Balanced: 3 Li2S + 2 AgF -> 2 LiF + 2 Li2Ag0.5S? Wait: 3 Li2S + Ag2S -> 2 Li3AgS2; with AgF: 4 Li2S + 2 AgF -> 2 LiF + 2 Li3AgS2!
            reac = {"Li2S": 4, "AgF": 2}
            prod = {"LiF": 2, "Li3AgS2": 2}
            eq_str = "4 Li2S + 2 AgF -> 2 LiF + 2 Li3AgS2"
            n_atoms_rxn = 16
        elif rxn_id == "PR_16_Sn":
            reac = {"SnS2": 1, "Li2S": 2}
            prod = {"Li4SnS4": 1}
            eq_str = "SnS2 + 2 Li2S -> Li4SnS4"
            n_atoms_rxn = 9
        if all(k in e_by_label for k in reac) and all(k in e_by_label for k in prod):
            de_rxn = sum(v * e_by_label[k] for k, v in prod.items()) - sum(v * e_by_label[k] for k, v in reac.items())
            rearrangement_results.append({
                "id": rxn_id,
                "equation": eq_str,
                "dE_rxn_eV": round(de_rxn, 4),
                "dE_per_atom_eV": round(de_rxn / n_atoms_rxn, 4),
                "favorable": bool(de_rxn < 0.0),
            })

    out_full = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "evaluated_count": len(valid),
        "ranked_candidates": ranked,
        "phase_rearrangement_energetics": rearrangement_results,
        "elemental_refs": [r for r in valid if r.get("is_elemental_ref")],
    }
    (work_dir / "results" / "stageA_68formulas_complete_atlas.json").write_text(json.dumps(out_full, indent=2), encoding="utf-8")
    print("Saved stageA_68formulas_complete_atlas.json with", len(ranked), "Born-stable ranked SEI phases!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, default=Path(r"D:\sei_expansion_v4"))
    ap.add_argument("--merge-only", action="store_true")
    args = ap.parse_args()

    if args.merge_only:
        analyze_hull_and_rearrangements(args.workdir)
        return

    cat_data = json.loads((args.workdir / "catalog_68formulas_v4.json").read_text(encoding="utf-8"))
    all_items = cat_data["catalog"] + cat_data["elemental_references"]
    # Interleave across 3 V100 GPUs sorted by nsites so load is balanced!
    all_items.sort(key=lambda x: x["nsites"])
    shards = [all_items[g::3] for g in range(3)]

    procs = []
    for g in range(3):
        p = mp.Process(target=worker_gpu, args=(g, shards[g], args.workdir))
        p.start()
        procs.append(p)
    for p in procs:
        p.join()

    analyze_hull_and_rearrangements(args.workdir)


if __name__ == "__main__":
    mp.freeze_support()
    main()
