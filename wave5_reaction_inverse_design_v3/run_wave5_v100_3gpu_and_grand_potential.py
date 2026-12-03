"""
Wave 5 Dedicated 3-GPU (V100-0, V100-1, V100-2) Crystal/Solid-Solution Screening
& Continuous Li-Open Grand-Potential Phase Diagram Engine (Section IV.1 & V).
- V100-0: Li-N-Cl, Li-N-Br, Li-S-N solid solutions, polymorphs & vacancy orderings + CI-NEB
- V100-1: Electropositive ternary nitrides (LiCaN, Li5SiN3, endpoints) + heterointerface stability
- V100-2: Polymorph repairs (CsF Fm-3m, alpha/beta-Li3N), Li4SSe, Li3YCl6, Li2SO3, & alloy endpoints
- Post-merge: Exact HiGHS LP Li-open grand-potential convex hulls Phi(mu_Li) across 0.0 -> 4.0 V vs Li/Li+,
  3-Class admission classification (Class 1 / Class 2 / Class 3), and thermodynamic audit of R01..R14!
All MLIP energies are strictly tagged `mlip_sevennet0_prescreened` (never conflated with DFT-verified).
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
from scipy.optimize import linprog

# Reuse helper functions from V4 engine (present in D:\sei_expansion_v4)
import sys
sys.path.insert(0, r"D:\sei_expansion_v4")
from run_stageA_v100_3gpu_screening import elastic_metrics_from_cij, hnf_rank_3d, load_mlip_calculator


def worker_wave5_gpu(gpu_id: int, items: list[dict], work_dir: Path):
    os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu_id)
    os.environ["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] = "1"
    import torch
    from ase.build import bulk
    from ase.filters import FrechetCellFilter
    from ase.io import read as ase_read
    from ase.mep import NEB
    from ase.optimize import FIRE
    from pymatgen.io.ase import AseAtomsAdaptor

    torch.set_num_threads(4)
    calc, model_name = load_mlip_calculator(Path(r"D:\sei_expansion_v4\models"), "cuda:0")
    neb_calcs = [load_mlip_calculator(Path(r"D:\sei_expansion_v4\models"), "cuda:0")[0] for _ in range(4)]

    out_path = work_dir / "results" / f"wave5_shard_v100_{gpu_id}.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cached_ok = {}
    if out_path.exists():
        try:
            for pr in json.loads(out_path.read_text(encoding="utf-8")).get("results", []):
                if "error" not in pr and "label" in pr:
                    cached_ok[pr["label"]] = pr
        except Exception:
            pass

    results = []
    voigt_strains = [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0), (1, 2, 0.5), (0, 2, 0.5), (0, 1, 0.5)]
    delta = 0.01
    EV_A3_TO_GPA = 160.21766208

    # Inject elemental Si (diamond) reference on GPU 2 so Si3N4/Li5SiN3/Li12Si7 have exact 0V Si0 endpoint!
    if gpu_id == 2:
        items = list(items) + [{
            "label": "REF_Si", "formula": "Si", "source": "ASE_bulk_diamond_Si",
            "gpu_slot": "V100-2", "priority": "Endpoint", "family": "elemental_ref",
            "nsites": 2, "cif_file": "__BULK_SI__", "configuration_type": "elemental_ref",
        }]

    for idx, entry in enumerate(items):
        label = entry["label"]
        if label in cached_ok:
            results.append(cached_ok[label])
            print(f"[V100-{gpu_id}] ({idx+1}/{len(items)}) {label:26s} | CACHED_OK", flush=True)
            continue
        t0 = time.time()
        try:
            if entry["cif_file"] == "__BULK_SI__":
                atoms = bulk("Si", "diamond", a=5.431)
            else:
                atoms = ase_read(str(work_dir / "cifs" / entry["cif_file"]))
            atoms.calc = calc
            max_rel_steps = 160 if len(atoms) > 80 else 220
            FIRE(FrechetCellFilter(atoms), logfile=None).run(fmax=0.025, steps=max_rel_steps)
            e_tot = float(atoms.get_potential_energy())
            n_at = len(atoms)
            e_pa = e_tot / n_at
            st_rel = AseAtomsAdaptor.get_structure(atoms)
            z_red = st_rel.composition.get_reduced_composition_and_factor()[1]
            v_m_cm3 = (st_rel.volume / z_red) * 0.602214076

            is_endpoint = entry["priority"] == "Endpoint" or entry["family"] == "elemental_ref"
            rec = {
                "label": label,
                "formula": entry["formula"],
                "reduced_formula": st_rel.composition.reduced_formula,
                "priority": entry["priority"],
                "family": entry["family"],
                "source": entry["source"],
                "configuration_type": entry["configuration_type"],
                "nsites": n_at,
                "model": model_name,
                "provenance_tag": "mlip_sevennet0_prescreened_pending_dft_crossval",
                "E_per_atom_eV": round(e_pa, 6),
                "E_per_reduced_fu_eV": round(e_tot / z_red, 6),
                "molar_volume_cm3_mol": round(v_m_cm3, 3),
            }

            # Compute 6x6 Cij for all non-endpoint priority structures (and Li5SiN3 up to 144 atoms with compact 35-step strain relax)
            if not is_endpoint:
                base_cell = atoms.get_cell().array.copy()
                C = np.zeros((6, 6), dtype=float)
                strain_steps = 25 if n_at > 80 else 55
                for comp_j, (a, b, fac) in enumerate(voigt_strains):
                    s_pm = []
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
                        FIRE(strained, logfile=None).run(fmax=0.03, steps=strain_steps)
                        s_pm.append(strained.get_stress(voigt=True) * EV_A3_TO_GPA)
                    C[:, comp_j] = (s_pm[1] - s_pm[0]) / (2.0 * delta)
                rec["elastic"] = elastic_metrics_from_cij(C)

                # HNF 3D Percolation Rank
                rec["HNF_rank_3p85A"] = hnf_rank_3d(st_rel, max_hop_A=3.85)
                rec["HNF_rank_4p30A"] = hnf_rank_3d(st_rel, max_hop_A=4.30)

                # Vacancy CI-NEB barrier (enforce inter-site relaxed separation >= 1.35 A to avoid split-site collapse)
                neb_em, hop_d = None, None
                if "Li" in [s.specie.symbol for s in st_rel]:
                    try:
                        abc = st_rel.lattice.abc
                        rep = [max(1, int(math.ceil(7.0 / L))) for L in abc]
                        sc = st_rel.copy()
                        sc.make_supercell(rep)
                        if len(sc) <= 180:
                            li_ids = [i for i, s in enumerate(sc) if s.specie.symbol == "Li"]
                            cand_pairs = []
                            for i0 in li_ids[:min(10, len(li_ids))]:
                                for j0 in li_ids:
                                    if i0 != j0:
                                        d_ij = sc.get_distance(i0, j0)
                                        if 2.15 <= d_ij <= 4.35:
                                            cand_pairs.append((d_ij, i0, j0))
                            cand_pairs.sort(key=lambda t: t[0])
                            tried_d = []
                            for d_ij, u_idx, v_idx in cand_pairs:
                                if any(abs(d_ij - td) < 0.12 for td in tried_d):
                                    continue
                                tried_d.append(d_ij)
                                pos_v = sc[v_idx].coords.copy()
                                sc_init = sc.copy()
                                sc_init.pop(v_idx)
                                u_v = u_idx if u_idx < v_idx else u_idx - 1
                                at_i = AseAtomsAdaptor.get_atoms(sc_init)
                                at_f = at_i.copy()
                                cell_sc = at_i.get_cell().array
                                inv_sc = np.linalg.inv(cell_sc)
                                df = (pos_v - at_i.positions[u_v]) @ inv_sc
                                df -= np.round(df)
                                at_f.positions[u_v] = at_i.positions[u_v] + df @ cell_sc

                                at_i.calc = calc
                                FIRE(at_i, logfile=None).run(fmax=0.035, steps=40)
                                e_ini = float(at_i.get_potential_energy())

                                at_f.calc = neb_calcs[3]
                                FIRE(at_f, logfile=None).run(fmax=0.035, steps=40)
                                e_fin = float(at_f.get_potential_energy())

                                disp = (at_f.positions[u_v] - at_i.positions[u_v]) @ inv_sc
                                disp -= np.round(disp)
                                sep = float(np.linalg.norm(disp @ cell_sc))
                                if sep >= 1.35:
                                    imgs = [at_i] + [at_i.copy() for _ in range(3)] + [at_f]
                                    for km, im in enumerate(imgs[1:-1]):
                                        im.calc = neb_calcs[km]
                                    neb = NEB(imgs, climb=True, allow_shared_calculator=True)
                                    neb.interpolate(mic=True)
                                    FIRE(neb, logfile=None).run(fmax=0.06, steps=50)
                                    e_im = [e_ini] + [float(im.get_potential_energy()) for im in imgs[1:-1]] + [e_fin]
                                    neb_em = round(max(e_im) - min(e_ini, e_fin), 4)
                                    hop_d = round(float(d_ij), 3)
                                    break
                                if len(tried_d) >= 3:
                                    break
                    except Exception as neb_exc:
                        rec["neb_warning"] = str(neb_exc)
                rec["MLIP_NEB_Em_eV"] = neb_em
                rec["min_Li_Li_hop_A"] = hop_d

            rec["elapsed_s"] = round(time.time() - t0, 2)
            results.append(rec)
            out_path.write_text(json.dumps({"gpu": gpu_id, "completed": len(results), "total": len(items), "results": results}, indent=2), encoding="utf-8")
            bg = rec.get("elastic", {}).get("Pugh_B_over_G", "-")
            egpa = rec.get("elastic", {}).get("E_VRH_GPa", "-")
            print(f"[V100-{gpu_id}] ({idx+1}/{len(items)}) {label:26s} | E={e_pa:.3f} | E_VRH={egpa} | B/G={bg} | Em={rec.get('MLIP_NEB_Em_eV','-')} ({rec['elapsed_s']}s)", flush=True)
        except Exception as exc:
            results.append({"label": label, "formula": entry["formula"], "error": str(exc)})
            out_path.write_text(json.dumps({"gpu": gpu_id, "completed": len(results), "total": len(items), "results": results}, indent=2), encoding="utf-8")
            print(f"[V100-{gpu_id}] ERROR {label}: {exc}", flush=True)


def compute_continuous_li_open_grand_potentials(work_dir: Path):
    """
    Merge V4 (86 phases) + Wave 5 (34 new polymorphs/solid solutions/alloys) = 120 phases on the SAME
    SevenNet-0_foundation scale, and compute exact continuous Li-open grand-potential convex hulls:
      Phi(mu_Li) = G - n_Li * mu_Li  across V = 0.00 -> 4.00 V vs Li/Li+ (step 0.05 V)
    Determines exact [V_red, V_ox] electrochemical stability window, 0V decomposition equilibria,
    3-Class Wave 5 admission labels, and thermodynamic dE_rxn for R01..R14!
    """
    from pymatgen.core import Composition

    # Load V4 complete atlas (64 Born-stable + 4 soft-mode + 18 refs)
    v4_atlas = json.loads(Path(r"D:\sei_expansion_v4\results\stageA_68formulas_complete_atlas.json").read_text(encoding="utf-8"))
    pool = []
    for r in v4_atlas["ranked_candidates"] + v4_atlas["elemental_refs"]:
        pool.append({
            "label": r["label"],
            "formula": r.get("label"),
            "reduced_formula": r["reduced_formula"],
            "E_per_atom_eV": r["E_per_atom_eV"],
            "E_per_reduced_fu_eV": r["E_per_reduced_fu_eV"],
            "molar_volume_cm3_mol": r["molar_volume_cm3_mol"],
            "is_ref": bool(r.get("is_elemental_ref")),
            "elastic": r.get("elastic"),
            "HNF_rank_3p85A": r.get("HNF_rank_3p85A"),
            "MLIP_NEB_Em_eV": r.get("MLIP_NEB_Em_eV"),
            "source_wave": "V4",
        })

    # Load Wave 5 shards
    w5_recs = []
    for g in range(3):
        p = work_dir / "results" / f"wave5_shard_v100_{g}.json"
        if p.exists():
            for r in json.loads(p.read_text(encoding="utf-8"))["results"]:
                if "error" not in r:
                    w5_recs.append(r)
                    pool.append({
                        "label": r["label"],
                        "formula": r["formula"],
                        "reduced_formula": r["reduced_formula"],
                        "E_per_atom_eV": r["E_per_atom_eV"],
                        "E_per_reduced_fu_eV": r["E_per_reduced_fu_eV"],
                        "molar_volume_cm3_mol": r["molar_volume_cm3_mol"],
                        "is_ref": r["family"] == "elemental_ref",
                        "elastic": r.get("elastic"),
                        "HNF_rank_3p85A": r.get("HNF_rank_3p85A"),
                        "MLIP_NEB_Em_eV": r.get("MLIP_NEB_Em_eV"),
                        "source_wave": "Wave5",
                        "priority": r.get("priority"),
                        "configuration_type": r.get("configuration_type"),
                    })

    els = sorted({el.symbol for r in pool for el in Composition(r["reduced_formula"]).elements})
    el_idx = {e: i for i, e in enumerate(els)}
    N_ph = len(pool)
    A = np.zeros((len(els), N_ph), dtype=float)
    E_fu = np.zeros(N_ph, dtype=float)
    n_li_vec = np.zeros(N_ph, dtype=float)
    n_nonli_vec = np.zeros(N_ph, dtype=float)
    Vm_fu = np.zeros(N_ph, dtype=float)

    for k, r in enumerate(pool):
        c = Composition(r["reduced_formula"])
        for el, amt in c.items():
            A[el_idx[el.symbol], k] = float(amt)
        E_fu[k] = r["E_per_atom_eV"] * c.num_atoms
        n_li_vec[k] = float(c["Li"]) if "Li" in c else 0.0
        n_nonli_vec[k] = float(c.num_atoms - n_li_vec[k])
        Vm_fu[k] = r["molar_volume_cm3_mol"]

    li_k = next(k for k, r in enumerate(pool) if r["label"] == "REF_Li")
    mu_Li0 = E_fu[li_k]

    # Non-Li rows of stoichiometric matrix for open-Li grand-potential LP:
    # At voltage V (mu_Li = mu_Li0 - V): minimize sum_j x_j * (E_j - n_Li_j * mu_Li) s.t. A_nonLi @ x == b_nonLi, x >= 0!
    nonli_rows = [i for i, e in enumerate(els) if e != "Li"]
    A_nonli = A[nonli_rows, :]

    voltages = np.round(np.linspace(0.0, 4.0, 81), 3)
    metallic_els = {"Ag", "Cu", "Bi", "Sb", "Sn", "Zn", "Al", "In", "Mg", "Ca", "La", "Y", "Sr", "Cs", "C", "B", "Si"}
    alloy_labels = {"Li3Bi", "Li3Sb", "Li7Sn2_mp30767_alloy", "Li22Sn5_mp1198729_alloy", "LiAg_mp2426_B2_alloy", "LiAl_mp1067_Zintl_alloy", "Li12Si7_mp1314_alloy", "REF_Li2C2"}

    # Evaluate grand-potential stability window for all Wave 5 structures + key V4 41-batch phases
    w5_labels = {r["label"] for r in w5_recs if r["family"] != "elemental_ref"}
    v4_key_41 = {
        "LiMgN", "Li3AlN2", "Li3BN2", "Li2Se", "Li2Te", "Li3AgS2",
        "Li3OCl", "Li3OBr", "Li2OHF", "Li2OHCl", "LiH",
        "Li2PO3F", "Li3BO3", "Li2B4O7", "Li3PO3S",
        "LaF3", "CaF2", "SrF2", "Li4SnS4", "LiAgS", "Li3Bi",
        "LiF", "Li2O", "Li2S", "AgF", "Ag2S", "LiCl", "LiBr", "LiOH",
    }

    gp_reports = []
    for k, r in enumerate(pool):
        if r["is_ref"] or (r["label"] not in w5_labels and r["label"] not in v4_key_41):
            continue
        b_nonli = A_nonli[:, k]
        if np.sum(b_nonli) < 1e-6:
            continue
        n_at = float(A[:, k].sum())
        n_nl = float(n_nonli_vec[k])

        stable_vs = []
        dphi_0V = None
        prods_0V = {}
        metal_vol_0V = 0.0
        alloy_vol_0V = 0.0

        for V in voltages:
            mu_li = mu_Li0 - float(V)
            phi_costs = E_fu - n_li_vec * mu_li
            phi_self = float(phi_costs[k])
            res = linprog(phi_costs, A_eq=A_nonli, b_eq=b_nonli, bounds=[(0, None)] * N_ph, method="highs")
            if not res.success:
                continue
            dphi_per_nonli = (float(res.fun) - phi_self) / n_nl
            dphi_per_at = (float(res.fun) - phi_self) / n_at
            if dphi_per_at > -0.008:
                stable_vs.append(float(V))
            if V == 0.0:
                dphi_0V = round(dphi_per_at, 4)
                tot_v = 0.0
                for j in range(N_ph):
                    mj = float(res.x[j])
                    if mj > 1e-4 and pool[j]["label"] != "REF_Li":
                        rf = pool[j]["reduced_formula"]
                        prods_0V[rf] = round(prods_0V.get(rf, 0.0) + mj, 3)
                        vc = mj * Vm_fu[j]
                        tot_v += vc
                        els_j = {el.symbol for el in Composition(rf).elements}
                        if els_j.issubset(metallic_els):
                            metal_vol_0V += vc
                        elif pool[j]["label"] in alloy_labels:
                            alloy_vol_0V += vc
                metal_vol_0V = round(100.0 * metal_vol_0V / max(tot_v, 1e-6), 2) if tot_v > 0 else 0.0
                alloy_vol_0V = round(100.0 * alloy_vol_0V / max(tot_v, 1e-6), 2) if tot_v > 0 else 0.0

        v_red = min(stable_vs) if stable_vs else None
        v_ox = max(stable_vs) if stable_vs else None

        # Assign strict Wave 5 3-Class Admission Label
        if dphi_0V is not None and dphi_0V > -0.008:
            adm_class = "Class_1_Intrinsically_Stable"
        elif dphi_0V is not None and dphi_0V > -0.15 and metal_vol_0V == 0.0 and alloy_vol_0V == 0.0:
            adm_class = "Class_2_Kinetically_Metastable"
        else:
            adm_class = "Class_3_Self_Passivating_or_Reconstructive"

        gp_reports.append({
            "label": r["label"],
            "formula": r["formula"],
            "reduced_formula": r["reduced_formula"],
            "source_wave": r["source_wave"],
            "provenance_tag": "mlip_sevennet0_prescreened_pending_dft_crossval",
            "E_per_atom_eV": r["E_per_atom_eV"],
            "elastic": r.get("elastic"),
            "HNF_rank_3p85A": r.get("HNF_rank_3p85A"),
            "MLIP_NEB_Em_eV": r.get("MLIP_NEB_Em_eV"),
            "grand_potential_open_Li": {
                "V_red_V_vs_Li": v_red,
                "V_ox_V_vs_Li": v_ox,
                "dPhi_0V_eV_per_atom": dphi_0V,
                "equilibrium_products_0V": prods_0V,
                "metallic_product_vol_pct": metal_vol_0V,
                "alloy_or_zintl_product_vol_pct": alloy_vol_0V,
                "admission_class": adm_class,
            },
        })

    # Compute exact reaction energies for R01..R13 using lowest-energy polymorph of each formula
    best_e_fu: dict[str, float] = {}
    for r in pool:
        f = r["formula"]
        e_fu = r["E_per_reduced_fu_eV"]
        if f not in best_e_fu or e_fu < best_e_fu[f]:
            best_e_fu[f] = e_fu
    best_e_fu["Li"] = mu_Li0
    for m in ("Y", "Sn", "La", "Ag", "Al", "Mg", "Ca", "Si"):
        if f"REF_{m}" in best_e_fu:
            best_e_fu[m] = best_e_fu[f"REF_{m}"]

    rxn_audit = [
        ("R01", "Li3N + 2LiCl -> Li5NCl2", {"Li3N": 1, "LiCl": 2}, {"Li5NCl2": 1}, 8),
        ("R02", "2Li3N + 3LiCl -> Li9N2Cl3", {"Li3N": 2, "LiCl": 3}, {"Li9N2Cl3": 1}, 14),
        ("R03", "Li3N + 3LiBr -> Li6NBr3", {"Li3N": 1, "LiBr": 3}, {"Li6NBr3": 1}, 10),
        ("R04", "Li2O + LiCl -> Li3OCl", {"Li2O": 1, "LiCl": 1}, {"Li3OCl": 1}, 5),
        ("R05", "LiOH + LiF -> Li2OHF", {"LiOH": 1, "LiF": 1}, {"Li2OHF": 1}, 6),
        ("R06", "Li2OHF + 2Li -> Li2O + LiF + LiH", {"Li2OHF": 1, "Li": 2}, {"Li2O": 1, "LiF": 1, "LiH": 1}, 8),
        ("R07", "Li2OHCl + 2Li -> Li2O + LiCl + LiH", {"Li2OHCl": 1, "Li": 2}, {"Li2O": 1, "LiCl": 1, "LiH": 1}, 8),
        ("R08", "Li3YCl6 + 3Li -> 6LiCl + Y", {"Li3YCl6": 1, "Li": 3}, {"LiCl": 6, "Y": 1}, 13),
        ("R09", "Li4SnS4 + 4Li -> 4Li2S + Sn", {"Li4SnS4": 1, "Li": 4}, {"Li2S": 4, "Sn": 1}, 13),
        ("R09_alloy", "2Li4SnS4 + 15Li -> 8Li2S + Li7Sn2 (alloying continuation!)", {"Li4SnS4": 2, "Li": 15}, {"Li2S": 8, "Li7Sn2": 1}, 33),
        ("R10", "Mg3N2 + Li3N -> 3LiMgN", {"Mg3N2": 1, "Li3N": 1}, {"LiMgN": 3}, 9),
        ("R10_Ca", "Ca3N2 + Li3N -> 3LiCaN", {"Ca3N2": 1, "Li3N": 1}, {"LiCaN": 3}, 9),
        ("R11", "LaF3 + 3Li -> 3LiF + La", {"LaF3": 1, "Li": 3}, {"LiF": 3, "La": 1}, 7),
        ("R12", "3Li2S + Li3N -> Li9S3N", {"Li2S": 3, "Li3N": 1}, {"Li9S3N": 1}, 13),
        ("R13", "LiPF6 + 3Li2O -> Li2PO3F + 5LiF", {"LiPO2F2": 1, "Li2O": 3}, {"Li2PO3F": 1, "LiF": 5}, 17),
    ]
    rxn_out = []
    for rid, eq, lhs, rhs, nat in rxn_audit:
        if all(k in best_e_fu for k in lhs) and all(k in best_e_fu for k in rhs):
            de = sum(v * best_e_fu[k] for k, v in rhs.items()) - sum(v * best_e_fu[k] for k, v in lhs.items())
            rxn_out.append({
                "id": rid, "equation": eq,
                "dE_rxn_eV_MLIP": round(de, 4),
                "dE_per_atom_eV_MLIP": round(de / nat, 4),
                "provenance_tag": "mlip_sevennet0_prescreened_pending_dft_crossval",
            })

    out_atlas = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "total_pool_structures": len(pool),
        "wave5_evaluated_count": len(w5_recs),
        "grand_potential_entries_count": len(gp_reports),
        "reaction_thermodynamics_MLIP_prescreen": rxn_out,
        "grand_potential_and_3class_atlas": gp_reports,
    }
    (work_dir / "results" / "wave5_grand_potential_and_solid_solution_atlas.json").write_text(json.dumps(out_atlas, indent=2), encoding="utf-8")
    print(f"SAVED wave5_grand_potential_and_solid_solution_atlas.json ({len(gp_reports)} entries, {len(rxn_out)} reactions)!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, default=Path(r"D:\sei_wave5_v3"))
    args = ap.parse_args()

    man = json.loads((args.workdir / "wave5_structure_manifest.json").read_text(encoding="utf-8"))["structures"]
    shards = {0: [], 1: [], 2: []}
    for s in man:
        g = int(s["gpu_slot"].split("-")[1])
        shards[g].append(s)

    procs = []
    for g in range(3):
        p = mp.Process(target=worker_wave5_gpu, args=(g, shards[g], args.workdir))
        p.start()
        procs.append(p)
    for p in procs:
        p.join()

    compute_continuous_li_open_grand_potentials(args.workdir)


if __name__ == "__main__":
    mp.freeze_support()
    main()
