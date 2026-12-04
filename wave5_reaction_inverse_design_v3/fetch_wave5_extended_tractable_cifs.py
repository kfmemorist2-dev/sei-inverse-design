"""
Fetches real ordered crystal CIFs (nsites <= 36, straightforward single-phase tractable structures!)
from Materials Project OPTIMADE for the remaining formulas in our 170-formula Wave 5 registry
(`sei_wave5_expanded_database_v3.json`) not yet covered in V4 (68) or Wave 5 Batch A-C (50).
"""
from __future__ import annotations

import json
import math
import re
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np


def canonical_alpha_reduced(formula: str) -> str:
    from math import gcd
    from functools import reduce
    toks = re.findall(r"([A-Z][a-z]?)([0-9]*)", formula)
    counts: dict[str, int] = {}
    for el, n in toks:
        counts[el] = counts.get(el, 0) + (int(n) if n else 1)
    g = reduce(gcd, counts.values())
    return "".join(f"{el}{counts[el] // g if counts[el] // g != 1 else ''}" for el in sorted(counts))


def write_simple_cif(path: Path, cell: np.ndarray, species: list[str], frac_coords: np.ndarray, title: str):
    a_v, b_v, c_v = cell[0], cell[1], cell[2]
    a, b, c = float(np.linalg.norm(a_v)), float(np.linalg.norm(b_v)), float(np.linalg.norm(c_v))
    al = math.degrees(math.acos(np.clip(np.dot(b_v, c_v) / (b * c), -1.0, 1.0)))
    be = math.degrees(math.acos(np.clip(np.dot(a_v, c_v) / (a * c), -1.0, 1.0)))
    ga = math.degrees(math.acos(np.clip(np.dot(a_v, b_v) / (a * b), -1.0, 1.0)))
    lines = [
        f"data_{title}",
        f"_cell_length_a    {a:.6f}",
        f"_cell_length_b    {b:.6f}",
        f"_cell_length_c    {c:.6f}",
        f"_cell_angle_alpha {al:.6f}",
        f"_cell_angle_beta  {be:.6f}",
        f"_cell_angle_gamma {ga:.6f}",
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


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    cifs_ext = w5 / "cifs_extended_170"
    cifs_ext.mkdir(parents=True, exist_ok=True)

    # Candidate formulas from the 170-formula Wave 5 registry not yet in V4/Batch A-C
    candidates = [
        # Nitridohalides & nitride-fluorides / iodides / bromides
        "Li3NF2", "Li5NF2", "Li7N2F", "Li4NBr", "Li5NI2", "Li6NI3", "Li7N2Cl", "Li7N2I",
        # Electropositive & main-group ternary nitrides
        "LiSrN", "LiBaN", "LiBeN", "Li3GaN2", "Li3InN2", "Li5GeN3", "Li5TiN3",
        "Li7PN4", "Li7VN4", "Li7NbN4", "Li7TaN4", "Li2ZrN2", "Li2HfN2", "Li2CeN2", "Li4FeN2",
        "Sr3N2", "BN", "LiSi2N3", "Li2SiN2",
        # Thionitrides, selenonitrides, argyrodites & thiophosphates
        "Li7S2N", "Li5SN", "Li9Se3N", "Li7P3S11", "Li6PS5Br", "Li6PS5I", "Li2S2", "Li2Se2",
        # Antiperovskites & hydroxyhalides
        "Li3OI", "Li3OF", "Li2OHBr", "Li2OHI",
        # Borates, phosphates, nitrates, sulfonates
        "LiPO3", "LiB3O5", "Li4B2O5", "Li6B4O9", "LiBO2", "Li2B2O4",
        "LiSO3F", "Li2S2O4", "Li2S2O3", "LiNO2", "LiNO3",
        # Ternary & binary halides
        "Li3ScCl6", "Li3ErCl6", "Li3LaCl6", "Li2MgCl4", "Li2ZnCl4", "Li2ZrCl6",
        "Li3AlF6", "Li2SiF6", "Li2TiF6", "YF3", "LaCl3", "CeF3", "BaF2", "CsCl", "CsBr", "RbF", "KF",
        # Alloys, Zintl & carbides/silicides/borides
        "Li3As", "LiSn", "LiZn", "LiIn", "LiMg", "Li2C2", "LiB", "Li4Si",
    ]

    # Exclude elements without PAW or tricky f-electron magnetic convergence for straightforward first-pass
    skip_els = {"Ce", "Er", "Fe", "V", "Nb", "Ta", "Hf"}

    fetched = []
    for f in candidates:
        red = canonical_alpha_reduced(f)
        flt = urllib.parse.quote(f'chemical_formula_reduced="{red}"')
        url = f"https://optimade.materialsproject.org/v1/structures?filter={flt}&page_limit=6"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SEI-Wave5-Ext/1.0"})
            with urllib.request.urlopen(req, timeout=12) as resp:
                data = json.loads(resp.read().decode("utf-8")).get("data", [])
            # Pick smallest ordered cell with nsites <= 36
            valid = []
            for d in data:
                attr = d["attributes"]
                ns = attr.get("nsites", 999)
                els = set(attr.get("elements", []))
                if ns <= 36 and not (els & skip_els):
                    valid.append((ns, d["id"], attr))
            if not valid:
                continue
            valid.sort(key=lambda x: x[0])
            ns, mp_id, attr = valid[0]
            cell = np.array(attr["lattice_vectors"], dtype=float)
            cart = np.array(attr["cartesian_site_positions"], dtype=float)
            species = list(attr["species_at_sites"])
            frac = cart @ np.linalg.inv(cell)
            label = f"{f}_{mp_id.replace('-', '')}"
            cif_name = f"{label}.cif"
            write_simple_cif(cifs_ext / cif_name, cell, species, frac, label)
            els_sorted = sorted(set(species))
            p40_ready = set(els_sorted).issubset({"Li", "F", "O", "N", "P", "S", "Ag"})
            fetched.append({
                "formula": f,
                "label": label,
                "mp_id": mp_id,
                "nsites": ns,
                "elements": els_sorted,
                "p40_paw_ready": p40_ready,
                "cif_file": cif_name,
            })
            print(f"[FETCHED] {f:10s} | {mp_id:10s} | nsites={ns:2d} | p40={str(p40_ready):5s} | els={els_sorted}", flush=True)
        except Exception as e:
            print(f"[SKIP]    {f:10s} | {e}", flush=True)

    fetched.sort(key=lambda x: (x["nsites"], x["formula"]))
    (w5 / "wave5_extended_170_manifest.json").write_text(
        json.dumps({"total_fetched": len(fetched), "structures": fetched}, indent=2), encoding="utf-8"
    )
    print(f"\nDONE: Fetched {len(fetched)} straightforward tractable single-phase CIFs (nsites <= 36)!")


if __name__ == "__main__":
    main()
