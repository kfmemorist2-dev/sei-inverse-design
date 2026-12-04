"""
Fetches the next wave (Batch G/H + V100 Wave 6) of tractable, solid-state inorganic crystalline SEI
lithium compounds (nsites <= 32, ZERO organic phases!) from Materials Project OPTIMADE:
  - Crystalline LiPON & phosphonitrides (Li2PO2N, LiPN2, Li7PN4, LiP)
  - Lithium silicates, aluminates, gallates, indates, germanates, stannates
  - High-modulus oxide coatings (Li2TiO3, Li2ZrO3, LiNbO3, LiTaO3, Li3NbO4, Li3TaO4, LiYO2, LiLaO2)
  - Solid-state amides, imides, borohydrides & alanates (LiNH2, Li2NH, LiBH4, LiAlH4, Li3AlH6)
  - Chloroaluminates, fluoroberyllates, fluoroaluminates, oxyhalides & chalcogenates (LiAlCl4, Li2BeF4, LiYF4, Li2O2, Li3SbS4, Li3AsS4, etc.)
"""
from __future__ import annotations

import json
import math
import re
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np

from fetch_wave5_extended_tractable_cifs import canonical_alpha_reduced, write_simple_cif


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    cifs_g = w5 / "cifs_inorganic_wave6"
    cifs_g.mkdir(parents=True, exist_ok=True)

    # Deduplicate against already-staged V4, Wave 5 Core, and Wave 5 Extended formulas
    already = set()
    for p in (
        Path(r"d:\博士课题\SEI\discovery_68formulas_v4\catalog_68formulas_v4.json"),
        w5 / "wave5_structure_manifest.json",
        w5 / "wave5_extended_170_manifest.json",
    ):
        if p.exists():
            d = json.loads(p.read_text(encoding="utf-8"))
            for it in d.get("catalog", d.get("structures", [])):
                f = it.get("formula") or it.get("formula_slot")
                if f:
                    already.add(canonical_alpha_reduced(f))

    candidates = [
        # Crystalline LiPON & phosphonitrides / phosphides
        "Li2PO2N", "LiPN2", "Li7PN4", "LiP", "Li3P7",
        # Lithium silicates & aluminosilicates
        "Li4SiO4", "Li2SiO3", "Li2Si2O5", "LiAlSiO4", "LiAlSi2O6",
        # Aluminates, gallates, indates, germanates, stannates
        "LiAlO2", "Li5AlO4", "LiGaO2", "LiInO2", "Li2GeO3", "Li4GeO4", "Li2SnO3", "Li8SnO6", "Li4GeS4",
        # High-modulus dielectric oxide coatings
        "Li2TiO3", "Li2ZrO3", "LiNbO3", "LiTaO3", "Li3NbO4", "Li3TaO4", "LiYO2", "LiLaO2",
        # Amides, imides, borohydrides & alanates
        "LiNH2", "Li2NH", "LiBH4", "LiAlH4", "Li3AlH6",
        # Complex halides, perovskites, peroxides & chalcogenides
        "LiAlCl4", "LiGaCl4", "Li2BeF4", "LiMgF3", "LiYF4", "Li2O2",
        "LiClO4", "LiClO3", "LiIO3", "LiBrO3", "Li2SeO3", "Li2SeO4", "Li2TeO3",
        "Li3SbS4", "Li3AsS4", "Li2ZnO2", "Li2MgO2", "LiCuS", "Li3CuS2", "Li2CuP",
        # Additional P/N/S/B/O/F/Cl ternary inorganic lithium compounds
        "Li3BS3", "Li3AlS3", "Li5AlS4", "Li2GeS3", "Li2SnS3", "Li3PS3O", "Li3PSe4",
        "Li3SbSe4", "Li3AsSe4", "Li2ZrF6", "Li2GeF6", "Li2SnF6", "Li3ScF6", "Li3GaF6", "Li3InF6",
    ]

    fetched = []
    seen_red = set(already)
    for f in candidates:
        red = canonical_alpha_reduced(f)
        if red in seen_red:
            continue
        flt = urllib.parse.quote(f'chemical_formula_reduced="{red}"')
        url = f"https://optimade.materialsproject.org/v1/structures?filter={flt}&page_limit=6"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SEI-Wave6-Inorg/1.0"})
            with urllib.request.urlopen(req, timeout=12) as resp:
                data = json.loads(resp.read().decode("utf-8")).get("data", [])
            valid = [(d["attributes"].get("nsites", 999), d["id"], d["attributes"])
                     for d in data if d["attributes"].get("nsites", 999) <= 32]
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
            write_simple_cif(cifs_g / cif_name, cell, species, frac, label)
            els_sorted = sorted(set(species))
            p40_ready = set(els_sorted).issubset({"Li", "F", "O", "N", "P", "S", "Ag"})
            seen_red.add(red)
            fetched.append({
                "formula": f, "label": label, "mp_id": mp_id, "nsites": ns,
                "elements": els_sorted, "p40_paw_ready": p40_ready, "cif_file": cif_name,
            })
            print(f"[WAVE6] {f:10s} | {mp_id:10s} | nsites={ns:2d} | p40={str(p40_ready):5s} | els={els_sorted}", flush=True)
        except Exception as e:
            print(f"[SKIP]  {f:10s} | {e}", flush=True)

    fetched.sort(key=lambda x: (x["nsites"], x["formula"]))
    (w5 / "wave6_inorganic_sei_manifest.json").write_text(
        json.dumps({"total_fetched": len(fetched), "structures": fetched}, indent=2), encoding="utf-8"
    )
    print(f"\nDONE: Fetched {len(fetched)} new solid-state inorganic crystalline SEI structures (nsites <= 32)!")


if __name__ == "__main__":
    main()
