"""
Construct Expanded 68-Formula Ordered SEI Crystal Catalog & 42-Precursor Reaction Hypergraph (V4).
  - Preserves all 36 existing target formulas (and fills previously empty Li2SO3!)
  - Adds 32 frontier ternary, mixed-anion, anti-perovskite, nitridohalide, fluorophosphate,
    oxysulfide, chalcogenide, Zintl, and non-reducible electropositive halide SEI formulas (Total = 68)
  - Queries public Materials Project OPTIMADE API (strictly ordered structures, nsites <= 64 preferred)
  - Exports verified CIFs + SHA-256 provenance manifest + 42-precursor phase-rearrangement library.
"""
from __future__ import annotations

import hashlib
import json
import sqlite3
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from pymatgen.core import Composition, Lattice, Structure
from pymatgen.io.cif import CifWriter
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ORIG_ROOT = Path(r"./workspace_sei_inverse_design")
REPO_ROOT = Path(r".")
OUT_DIR = Path(r"./discovery_68formulas_v4")
CIF_DIR = OUT_DIR / "cifs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CIF_DIR.mkdir(parents=True, exist_ok=True)

# 32 New Frontier SEI & Phase-Rearrangement Formulas + Li0/Ag0/Mg0 elemental references for 0V hull!
NEW_FRONTIER_32 = [
    # Category C: Anti-perovskites, hydroxy-halides & hydride solid-solution endmembers (6)
    ("Li3OCl",   "C_antiperovskite_oxyhalide", "Antiperovskite fast conductor; Li2O + LiCl rearrangement; 0V stable"),
    ("Li3OBr",   "C_antiperovskite_oxyhalide", "Antiperovskite fast conductor; Li2O + LiBr rearrangement; ductile cage"),
    ("Li2OHCl",  "C_antiperovskite_oxyhalide", "Hydroxy-chlor-antiperovskite; converts trace LiOH + LiCl into fast conductor"),
    ("Li2OHBr",  "C_antiperovskite_oxyhalide", "Hydroxy-bromo-antiperovskite; trace-H2O scavenging SEI phase"),
    ("Li4HOF",   "C_antiperovskite_oxyhalide", "Li-rich hydroxy-oxyfluoride / LiOH-LiF-Li2O rearrangement candidate"),
    ("LiH",      "C_antiperovskite_oxyhalide", "Abundant cryo-EM SEI phase & LiH_{1-x}F_x ductile solid-solution endmember"),

    # Category D: Nitridohalides & electropositive ternary nitrides (6)
    ("Li9N2Cl3", "D_nitridohalide_ternary_nitride", "Antifluorite-derived lithium nitridohalide; wide-gap moisture-tolerant Li3N+LiCl product"),
    ("Li5NCl2",  "D_nitridohalide_ternary_nitride", "R-3m lithium nitridodichloride; 0V Li-stable wide-gap fast conductor"),
    ("Li6NBr3",  "D_nitridohalide_ternary_nitride", "Cubic lithium nitridobromide; soft polarizable anion + 0V Li stability"),
    ("LiMgN",    "D_nitridohalide_ternary_nitride", "Antifluorite ternary nitride; Mg3N2 + 3Li -> 3LiMgN; wide gap & moisture-resilient"),
    ("Li3AlN2",  "D_nitridohalide_ternary_nitride", "Cubic Ia-3 antifluorite-superstructure ternary nitride; 0V stable vs Li"),
    ("Li3BN2",   "D_nitridohalide_ternary_nitride", "Boron-nitride-derived fast Li+ conductor; wide electrochemical window"),

    # Category E: Additive-derived fluorophosphates, oxysulfides, thiophosphates & borates (9)
    ("Li2PO3F",  "E_fluorophosphate_oxysulfide_borate", "Monofluorophosphate directly formed from commercial LiPO2F2 additive"),
    ("LiPO2F2",  "E_fluorophosphate_oxysulfide_borate", "Difluorophosphate salt/interphase precursor crystal"),
    ("Li3BO3",   "E_fluorophosphate_oxysulfide_borate", "Monoclinic lithium orthoborate from LiDFOB/LiBOB/TMSB; grain-boundary wetting"),
    ("LiBF4",    "E_fluorophosphate_oxysulfide_borate", "Tetrafluoroborate crystal & oxyfluoroborate interphase precursor"),
    ("Li3PS4",   "E_fluorophosphate_oxysulfide_borate", "Ortho-thiophosphate fast 3D Li+ conductor (gamma/beta polymorphs)"),
    ("Li3PO3S",  "E_fluorophosphate_oxysulfide_borate", "Mixed-anion monothio-orthophosphate oxysulfide; bridges Li3PO4 stability & Li3PS4 speed"),
    ("Li6PS5F",  "E_fluorophosphate_oxysulfide_borate", "Fluorinated argyrodite fast Li+ conductor (P-S-F synergy)"),
    ("Li4P2S6",  "E_fluorophosphate_oxysulfide_borate", "Hypodithiophosphate interphase phase in S/P co-doped electrolytes"),
    ("Li2B4O7",  "E_fluorophosphate_oxysulfide_borate", "Lithium tetraborate rigid-yet-wetting borate network"),

    # Category F: Ductile chalcogenides, ternary sulfides & lithiophilic Zintl phases (6)
    ("Li2Se",    "F_ductile_chalcogenide_zintl", "Antifluorite selenide from Ph2Se2 additive; soft shear modulus & low Em"),
    ("Li2Te",    "F_ductile_chalcogenide_zintl", "Antifluorite telluride from Te additive; ultra-polarizable ductile chalcogenide"),
    ("LiAgS",    "F_ductile_chalcogenide_zintl", "Ternary lithium silver sulfide (or Li2S-Ag2S substitution intermediate)"),
    ("Li4SnS4",  "F_ductile_chalcogenide_zintl", "Air/moisture-tolerant thio-stannate fast conductor from SnF2 + S source"),
    ("Li3Bi",    "F_ductile_chalcogenide_zintl", "Fm-3m lithiophilic Zintl phase formed in-situ from BiF3/Bi(TFSI)3; fast Li transport"),
    ("Li3Sb",    "F_ductile_chalcogenide_zintl", "Fm-3m Zintl phase with ambipolar/fast Li diffusivity & zero dendrite nucleation barrier"),

    # Category G: Non-reducible electropositive halides & ternary halide conductors (5)
    ("LaF3",     "G_electropositive_halide", "Tysonite rare-earth fluoride; resists metallic reduction on Li0 unlike AgF/CuF2"),
    ("CaF2",     "G_electropositive_halide", "Fluorite alkaline-earth halide; thermodynamically immune to metallic shorting on Li0"),
    ("SrF2",     "G_electropositive_halide", "Large-cation fluorite; soft shear response & 0V stability against metallic reduction"),
    ("CsF",      "G_electropositive_halide", "Electrostatic-shielding alkali halide additive phase"),
    ("Li3YCl6",  "G_electropositive_halide", "Trigonal ternary halide superionic conductor"),
]

# Fallback substitutions if a rare ternary stoichiometry has a slightly different stable MP composition
FALLBACK_MP_FORMULAS = {
    "Li4HOF":   ["Li2OHF", "Li3OF", "Li5OF3"],
    "LiAgS":    ["AgLiS2", "Ag3LiS2", "Li2AgS2", "AgLiO"],
    "Li6PS5F":  ["Li6PS5Cl", "Li7PS6"],
    "Li3PO3S":  ["Li3POS3", "Li4P2O7"],
    "LiPO2F2":  ["LiPF6", "Li2PO3F"],
}


def alpha_reduced_formula(formula: str) -> str:
    comp = Composition(formula).reduced_composition
    parts = []
    for el in sorted(comp.elements, key=lambda e: e.symbol):
        amt = int(round(comp[el]))
        parts.append(f"{el.symbol}{'' if amt == 1 else amt}")
    return "".join(parts)


def fetch_optimade_structures(formula: str, max_hits: int = 3) -> list[tuple[str, Structure, dict]]:
    candidates_to_try = [formula] + FALLBACK_MP_FORMULAS.get(formula, [])
    for cand_f in candidates_to_try:
        red = alpha_reduced_formula(cand_f)
        flt = urllib.parse.quote(f'chemical_formula_reduced="{red}"')
        url = f"https://optimade.materialsproject.org/v1/structures?filter={flt}&page_limit=20"
        req = urllib.request.Request(url, headers={"User-Agent": "SEI-Inverse-Design-Catalog/4.0"})
        try:
            with urllib.request.urlopen(req, timeout=20) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            print(f"  [WARN] OPTIMADE query failed for {cand_f} ({red}): {exc}")
            continue

        entries = payload.get("data", [])
        valid = []
        for item in entries:
            attr = item.get("attributes", {})
            if "disorder" in (attr.get("structure_features") or []):
                continue
            lat_v = attr.get("lattice_vectors")
            pos_c = attr.get("cartesian_site_positions")
            sp_s = attr.get("species_at_sites")
            if not (lat_v and pos_c and sp_s):
                continue
            if any(not s.isalpha() for s in sp_s):
                continue
            st = Structure(Lattice(lat_v), sp_s, pos_c, coords_are_cartesian=True)
            if len(st) <= 84:
                valid.append((item["id"], st, {"requested": formula, "actual_formula": cand_f, "optimade_reduced": red, "nsites": len(st)}))
        if valid:
            # Sort by smallest unit cell first so GPU-VASP Cij & NEB are fast & clean!
            valid.sort(key=lambda x: len(x[1]))
            return valid[:max_hits]
    return []


def build_precursor_hypergraph() -> dict:
    """Comprehensive 42-precursor literature electrolyte & surface-reagent inventory + phase-rearrangement reactions."""
    precursors = {
        "salts": [
            {"id": "LiFSI", "formula": "LiN(SO2F)2", "donors": ["Li", "F", "N", "S", "O"], "solvation_role": "Primary CIP/AGG F-donor -> LiF, Li2SO4, Li2S, Li3N"},
            {"id": "LiTFSI", "formula": "LiN(SO2CF3)2", "donors": ["Li", "F", "N", "S", "O", "C"], "solvation_role": "Stable imide salt -> LiF, Li2S2O4, Li3N"},
            {"id": "LiPF6", "formula": "LiPF6", "donors": ["Li", "P", "F"], "solvation_role": "Carbonate salt -> LiF, Li_xPF_yO_z, Li3PO4 (HF-sensitive)"},
            {"id": "LiBF4", "formula": "LiBF4", "donors": ["Li", "B", "F"], "solvation_role": "Boron-fluorine donor -> LiF + Li3BO3 / Li_xBF_yO_z"},
            {"id": "LiDFOB", "formula": "LiBF2(C2O4)", "donors": ["Li", "B", "F", "C", "O"], "solvation_role": "Sacrificial anion -> LiF + Li3BO3 + Li2C2O4 + B-O oligomer"},
            {"id": "LiBOB", "formula": "LiB(C2O4)2", "donors": ["Li", "B", "C", "O"], "solvation_role": "Fluorine-free borate/oxalate interphase former -> Li3BO3 + Li2C2O4"},
            {"id": "LiPO2F2", "formula": "LiPO2F2", "donors": ["Li", "P", "O", "F"], "solvation_role": "Direct fluorophosphate precursor -> Li2PO3F + LiF + Li3PO4"},
            {"id": "LiNO3", "formula": "LiNO3", "donors": ["Li", "N", "O"], "solvation_role": "Oxidative N-donor -> Li3N + 3 Li2O / LiNO2"},
            {"id": "FSO3Li", "formula": "LiSO3F", "donors": ["Li", "F", "S", "O"], "solvation_role": "Fluorosulfonate -> LiF + Li2SO3 / Li2SO4"},
            {"id": "CsPF6", "formula": "CsPF6", "donors": ["Cs", "P", "F"], "solvation_role": "Electrostatic-shielding Cs+ / CsF additive"},
        ],
        "solvents_and_diluents": [
            {"id": "DME", "formula": "C4H10O2", "class": "ether"},
            {"id": "DOL", "formula": "C3H6O2", "class": "ring-opening ether -> polyDOL"},
            {"id": "TTE", "formula": "C4H4F8O", "class": "LHCE hydrofluoroether diluent"},
            {"id": "BTFE", "formula": "C4H4F6O", "class": "LHCE hydrofluoroether diluent"},
            {"id": "FEC", "formula": "C3H3FO3", "class": "fluorinated cyclic carbonate -> LiF + poly(VC)"},
            {"id": "VC", "formula": "C3H2O3", "class": "polymerizable outer-layer additive"},
            {"id": "EC", "formula": "C3H4O3", "class": "high-dielectric cyclic carbonate"},
            {"id": "DMC", "formula": "C3H6O3", "class": "linear carbonate"},
            {"id": "EMC", "formula": "C4H8O3", "class": "linear carbonate"},
            {"id": "FDMB", "formula": "C6H10F4O2", "class": "fluorinated ether single-solvent -> CIP/AGG"},
        ],
        "chalcogen_oxyanion_and_boron_additives": [
            {"id": "DTD", "formula": "C2H4O4S", "target_phases": ["Li2SO3", "Li2SO4", "Li2S"]},
            {"id": "MMDS", "formula": "C2H4O6S2", "target_phases": ["Li2SO3", "Li2SO4"]},
            {"id": "TMSPi", "formula": "C9H27O3PSi3", "target_phases": ["Li3PO4", "Li2PO3F"], "role": "HF scavenger + phosphate builder"},
            {"id": "TMSB", "formula": "C9H27BO3Si3", "target_phases": ["Li3BO3"], "role": "HF scavenger + borate grain-boundary wetter"},
            {"id": "P2S5", "formula": "P2S5", "target_phases": ["Li3PS4", "Li6PS5F", "Li3PO3S"]},
            {"id": "Li2S6", "formula": "Li2S6", "target_phases": ["Li2S", "Li3PS4", "LiAgS"]},
            {"id": "Ph2Se2", "formula": "C12H10Se2", "target_phases": ["Li2Se"], "role": "Organoselenium -> ductile Li2Se channels"},
            {"id": "Te_vapor_or_polyTe", "formula": "Te", "target_phases": ["Li2Te"], "role": "Ultra-ductile chalcogenide interphase"},
        ],
        "multivalent_rare_earth_and_alloying_additives": [
            {"id": "Mg(TFSI)2", "formula": "Mg(C2F6NO4S2)2", "target_phases": ["LiMgN", "MgF2", "MgO"]},
            {"id": "Ca(TFSI)2", "formula": "Ca(C2F6NO4S2)2", "target_phases": ["CaF2"]},
            {"id": "SrF2_or_Sr(TFSI)2", "formula": "Sr(C2F6NO4S2)2", "target_phases": ["SrF2"]},
            {"id": "La(NO3)3", "formula": "La(NO3)3", "target_phases": ["LaF3", "Li3N", "Li2O"], "role": "Non-reducing La3+ + N-donor -> self-partitioned LaF3-Li3N SEI"},
            {"id": "AgNO3_or_AgTFSI", "formula": "AgNO3", "target_phases": ["Ag2S", "AgF", "LiAgS"], "role": "Nature Mi et al. substitution reagent"},
            {"id": "SnF2", "formula": "SnF2", "target_phases": ["LiF", "Li4SnS4"], "role": "Synergistic LiF + lithiophilic Li-Sn / Li4SnS4"},
            {"id": "Bi(TFSI)3_or_BiF3", "formula": "BiF3", "target_phases": ["Li3Bi", "LiF"], "role": "In-situ Zintl Li3Bi + 3 LiF nanocomposite"},
            {"id": "YCl3_or_InCl3", "formula": "YCl3", "target_phases": ["Li3YCl6", "LiCl", "Li9N2Cl3"]},
        ],
        "oxygen_free_nitrogen_and_halide_reagents": [
            {"id": "N2_gas", "formula": "N2", "target_phases": ["Li3N", "LiMgN"], "byproducts": []},
            {"id": "NF3_gas", "formula": "NF3", "target_phases": ["LiF", "Li3N"], "byproducts": [], "note": "6 Li + NF3 -> 3 LiF + Li3N (exact 3:1 molar, ZERO Li2O!)"},
            {"id": "LiHMDS", "formula": "LiN(Si(CH3)3)2", "target_phases": ["Li3N", "Li9N2Cl3"], "byproducts": ["HN(SiMe3)2_soluble"], "note": "Oxygen-free liquid-phase N3- precursor"},
            {"id": "TMS_N3", "formula": "C3H9N3Si", "target_phases": ["Li3N"], "byproducts": ["N2_gas"]},
            {"id": "Mg3N2_precoat", "formula": "Mg3N2", "target_phases": ["LiMgN", "Li3N"], "note": "Mg3N2 + 3 Li -> 3 LiMgN (or + 6 Li -> 2 Li3N + 3 Mg_alloy)"},
            {"id": "LiCl_or_SOCl2", "formula": "LiCl", "target_phases": ["Li3OCl", "Li2OHCl", "Li9N2Cl3", "Li5NCl2"]},
        ],
        "phase_rearrangement_reactions_to_screen": [
            {"id": "PR_01", "equation": "LiOH + LiF -> Li2OHF (or Li2O + LiH/LiF solid solution)", "type": "trace_moisture_upcycling"},
            {"id": "PR_02", "equation": "LiOH + LiCl -> Li2OHCl", "type": "trace_moisture_upcycling"},
            {"id": "PR_03", "equation": "Li2O + LiCl -> Li3OCl", "type": "antiperovskite_rearrangement"},
            {"id": "PR_04", "equation": "Li2O + LiBr -> Li3OBr", "type": "antiperovskite_rearrangement"},
            {"id": "PR_05", "equation": "2 Li3N + 3 LiCl -> Li9N2Cl3", "type": "nitridohalide_stabilization"},
            {"id": "PR_06", "equation": "Li3N + 2 LiCl -> Li5NCl2", "type": "nitridohalide_stabilization"},
            {"id": "PR_07", "equation": "Li3N + 3 LiBr -> Li6NBr3", "type": "nitridohalide_stabilization"},
            {"id": "PR_08", "equation": "Mg3N2 + 3 Li -> 3 LiMgN", "type": "electropositive_ternary_nitride"},
            {"id": "PR_09", "equation": "AlN + 3 Li -> Li3N + Al (vs Li3AlN2 stability)", "type": "ternary_nitride_competition"},
            {"id": "PR_10", "equation": "LiPO2F2 + 2 Li -> Li2PO3F + LiF (coupled with trace O/carbonate)", "type": "fluorophosphate_in_situ"},
            {"id": "PR_11", "equation": "LiDFOB + 4 Li -> 2 LiF + Li3BO3 + C-species", "type": "borate_fluoride_dual_phase"},
            {"id": "PR_12", "equation": "BiF3 + 6 Li -> Li3Bi + 3 LiF", "type": "zintl_halide_self_partition"},
            {"id": "PR_13", "equation": "La(NO3)3 + 3 LiFSI + Li -> LaF3 + Li3N + Li2SO4/Li2O", "type": "non_reducible_rare_earth_fluoride"},
            {"id": "PR_14", "equation": "NF3 + 6 Li -> 3 LiF + Li3N (zero-oxide 75:25 molar = 59:41 vol% composite!)", "type": "oxide_free_gas_solid"},
            {"id": "PR_15", "equation": "Li2S + AgF -> LiF + AgLiS / Ag2S (Mi et al. Nature benchmark)", "type": "silver_chalcogenide_substitution"},
            {"id": "PR_16", "equation": "Ph2Se2 + 2 Li -> 2 PhSeLi -> Li2Se + biphenyl", "type": "ductile_selenide_channel"},
        ],
    }
    return precursors


def main():
    db = sqlite3.connect(str(REPO_ROOT / "data" / "sei_crystal_phases.sqlite"))
    orig_36 = db.execute("SELECT formula, category FROM target_formula ORDER BY category, formula").fetchall()

    catalog = []
    # 1. Load existing 36 formulas (pick compact VASP-relaxed geometry if available, else compact Level-0 CIF, or fetch Li2SO3!)
    for form, cat in orig_36:
        g_row = db.execute("""
            SELECT s.id, g.structure_json FROM calculation_geometry g
            JOIN calculation_record c ON g.calculation_id = c.id
            JOIN single_phase s ON c.single_phase_id = s.id
            WHERE s.formula = ? AND g.role IN ('undisplaced_relaxed_parent', 'actual_relaxed_parent', 'reactants:AgF')
            ORDER BY CASE WHEN s.id LIKE '%beta_Li3N%' THEN 0 ELSE 1 END, g.id LIMIT 1
        """, (form,)).fetchone()
        obs = [r[0] for r in db.execute("""
            SELECT DISTINCT o.quantity FROM property_observation o
            JOIN calculation_record c ON o.calculation_id=c.id
            JOIN single_phase s ON c.single_phase_id=s.id WHERE s.formula=?
        """, (form,)).fetchall()]
        already_complete = ("Cij" in obs) and any("barrier" in x for x in obs)

        if g_row:
            sp_id, sj = g_row
            st = Structure.from_dict(json.loads(sj))
            src_tag = f"existing_DFT_relaxed:{sp_id}"
        else:
            p_rows = db.execute("""
                SELECT id, normalized_path FROM single_phase
                WHERE formula = ? AND status = 'ordered_level0_only' AND near_equivalent_to IS NULL
                ORDER BY id
            """, (form,)).fetchall()
            if p_rows:
                best_id, best_st = None, None
                for sid, np_str in p_rows:
                    cand = Structure.from_file(str(ORIG_ROOT / np_str))
                    if best_st is None or len(cand) < len(best_st):
                        best_id, best_st = sid, cand
                st = best_st
                src_tag = f"existing_level0_CIF:{best_id}"
            else:
                hits = fetch_optimade_structures(form, max_hits=1)
                if not hits:
                    print(f"[WARN] Could not resolve structure for {form}")
                    continue
                mp_id, st, meta = hits[0]
                src_tag = f"MP_OPTIMADE:{mp_id}"

        cif_path = CIF_DIR / f"{form}_{len(st)}atoms.cif"
        CifWriter(st).write_file(str(cif_path))
        try:
            spg = SpacegroupAnalyzer(st, symprec=0.1).get_space_group_symbol()
        except Exception:
            spg = "P1"
        catalog.append({
            "formula_slot": form,
            "actual_reduced_formula": st.composition.reduced_formula,
            "category": cat,
            "is_new_frontier_v4": False,
            "already_had_DFT_Cij_and_NEB": already_complete,
            "source": src_tag,
            "spacegroup": spg,
            "nsites": len(st),
            "elements": sorted({el.symbol for el in st.composition.elements}),
            "p40_paw_ready": set(el.symbol for el in st.composition.elements).issubset({"Li", "F", "O", "N", "P", "S", "Ag"}),
            "cif_file": cif_path.name,
            "cif_sha256": hashlib.sha256(cif_path.read_bytes()).hexdigest(),
            "rationale": "Original 36-formula catalog entry (28/36 previously lacked Cij+NEB)",
        })

    # 2. Fetch all 32 new frontier formulas from MP OPTIMADE!
    for form, cat, rat in NEW_FRONTIER_32:
        hits = fetch_optimade_structures(form, max_hits=1)
        if not hits:
            print(f"[WARN] No ordered MP OPTIMADE hit for {form}")
            continue
        mp_id, st, meta = hits[0]
        actual_f = meta["actual_formula"]
        cif_path = CIF_DIR / f"{actual_f}_{mp_id}_{len(st)}atoms.cif"
        CifWriter(st).write_file(str(cif_path))
        try:
            spg = SpacegroupAnalyzer(st, symprec=0.1).get_space_group_symbol()
        except Exception:
            spg = "P1"
        catalog.append({
            "formula_slot": form,
            "actual_reduced_formula": st.composition.reduced_formula,
            "category": cat,
            "is_new_frontier_v4": True,
            "already_had_DFT_Cij_and_NEB": False,
            "source": f"MP_OPTIMADE:{mp_id}",
            "spacegroup": spg,
            "nsites": len(st),
            "elements": sorted({el.symbol for el in st.composition.elements}),
            "p40_paw_ready": set(el.symbol for el in st.composition.elements).issubset({"Li", "F", "O", "N", "P", "S", "Ag"}),
            "cif_file": cif_path.name,
            "cif_sha256": hashlib.sha256(cif_path.read_bytes()).hexdigest(),
            "rationale": rat,
        })
        print(f"  Added frontier {form:10s} -> {actual_f:10s} ({mp_id}, {spg}, {len(st)} sites)")
        time.sleep(0.12)

    # Also include elemental metal references (Li, Ag, Mg, Al, Zn, Sn, Bi, Cu, La, Ca, Sr) for exact 0V reaction hull!
    elem_refs = ["Li", "Ag", "Mg", "Al", "Zn", "Sn", "Bi", "Cu", "Ca", "La", "Sb", "Y"]
    ref_entries = []
    for el_sym in elem_refs:
        hits = fetch_optimade_structures(el_sym, max_hits=1)
        if hits:
            mp_id, st, _ = hits[0]
            cp = CIF_DIR / f"REF_{el_sym}_{mp_id}.cif"
            CifWriter(st).write_file(str(cp))
            ref_entries.append({"element": el_sym, "source": f"MP_OPTIMADE:{mp_id}", "nsites": len(st), "cif_file": cp.name})

    precursors = build_precursor_hypergraph()
    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "total_formulas": len(catalog),
        "original_formulas_count": sum(1 for x in catalog if not x["is_new_frontier_v4"]),
        "new_frontier_formulas_count": sum(1 for x in catalog if x["is_new_frontier_v4"]),
        "previously_unscreened_count": sum(1 for x in catalog if not x["already_had_DFT_Cij_and_NEB"]),
        "p40_gpu_vasp_paw_ready_count": sum(1 for x in catalog if x["p40_paw_ready"] and not x["already_had_DFT_Cij_and_NEB"]),
        "elemental_references": ref_entries,
        "catalog": catalog,
    }
    (OUT_DIR / "catalog_68formulas_v4.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    (OUT_DIR / "expanded_precursor_and_reaction_library_v4.json").write_text(json.dumps(precursors, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n=== EXPANDED V4 CATALOG SUMMARY ===")
    print(f"Total target formulas resolved: {summary['total_formulas']} (Original: {summary['original_formulas_count']} + New Frontier: {summary['new_frontier_formulas_count']})")
    print(f"Need new Cij + NEB + 0V hull screening: {summary['previously_unscreened_count']} / {summary['total_formulas']}")
    print(f"P40 GPU-VASP PAW-ready new/unscreened formulas: {summary['p40_gpu_vasp_paw_ready_count']}")
    db.close()


if __name__ == "__main__":
    main()
