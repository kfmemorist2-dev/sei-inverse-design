"""
Wave 7 Broad Solid-State Inorganic Lithium-Compound Crystal Fetcher (nsites <= 32, ZERO organics).
Systematically fills ALL remaining SEI-relevant lithium-containing crystalline inorganic families
from Materials Project OPTIMADE:
  - Phosphoselenides, phosphonitrides, polyphosphates, polyborates, thioborates
  - Thiosilicates, thiogermanates, thioaluminates, phosphides (Li-Si/Ge/Sn/Al/Ga/In-P/S/Se)
  - Cyanamides, azides, orthonitrates, selenates, tellurates, disulfates
  - Ternary fluorides, chlorides, bromides, iodides (Li-Be/Mg/Ca/Sr/Ba/Zr/Y/In/Sc/Zn-X)
  - Ternary nitrides & complex hydrides/imides, high-modulus dielectric lithium oxides
"""
from __future__ import annotations

import json
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np

from fetch_wave5_extended_tractable_cifs import canonical_alpha_reduced, write_simple_cif


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    cifs_w7 = w5 / "cifs_inorganic_wave7"
    cifs_w7.mkdir(parents=True, exist_ok=True)

    already = set()
    for p in (
        Path(r"d:\博士课题\SEI\discovery_68formulas_v4\catalog_68formulas_v4.json"),
        w5 / "wave5_structure_manifest.json",
        w5 / "wave5_extended_170_manifest.json",
        w5 / "wave6_inorganic_sei_manifest.json",
    ):
        if p.exists():
            d = json.loads(p.read_text(encoding="utf-8"))
            for it in d.get("catalog", d.get("structures", [])):
                f = it.get("formula") or it.get("formula_slot")
                if f:
                    already.add(canonical_alpha_reduced(f))

    candidates = [
        # P/S/Se/N/O lithium compounds
        "Li3PSe4", "Li4P2Se6", "Li7PN4", "LiPO3", "Li2S2O7", "Li2S2O3", "Li2S2O4",
        "Li2SeO3", "Li2SeO4", "Li2TeO4", "LiN3", "Li3NO3", "Li3NO4", "Li2CN2", "LiCN", "LiOCN", "LiSCN",
        # Borates & thioborates
        "Li6B4O9", "LiB3S5", "Li2B2S5", "Li3B7O12", "LiBCl4",
        # Chalcogenides & pnictides (Si/Ge/Sn/Al/Ga/In/As/Sb)
        "Li4GeS4", "Li2GeS3", "Li4SiS4", "Li2SiS3", "Li3AlS3", "Li5AlS4", "Li5GaS4",
        "LiGaS2", "LiInS2", "LiInSe2", "LiGaSe2", "LiAlSe2",
        "Li3AsS4", "Li3SbSe4", "Li3AsSe4", "Li8SiP4", "Li8GeP4", "Li8SnP4",
        "Li2SiP2", "Li3AlP2", "Li3GaP2", "Li3InP2", "LiMgP", "LiZnP", "LiMgAs", "LiZnAs",
        # Ternary halides & oxyhalides
        "Li2BeF4", "LiMgF3", "LiCaF3", "LiSrF3", "LiBaF3",
        "Li2ZrCl6", "Li2TiCl6", "Li3YBr6", "Li3InBr6", "Li3ScBr6",
        "Li2MgBr4", "Li2ZnBr4", "Li2MgI4", "Li2ZnI4", "Li2BeCl4", "Li2CaCl4",
        "Li3OI", "Li2OHBr",
        # Ternary nitrides & oxides
        "Li3GaN2", "Li3InN2", "Li5GeN3", "Li5TiN3", "Li2SnN2", "Li2SiN2",
        "Li4Ti5O12", "LiAl5O8", "LiGa5O8", "Li3BiO4", "Li3SbO4", "LiSbO3", "LiBiO2",
        "Li3AsO4", "Li2ZnO2", "Li2MgO2", "Li2CaO2", "Li2SrO2", "Li2BaO2",
        "Li2CO3", "Li2Se", "Li2Te", "Li3P7", "LiP5", "LiP7",
        # Additional Li-alloy / intermetallic / silicide / germanide / boride endpoints
        "Li3Si", "Li15Si4", "Li22Si5", "Li7Ge2", "Li15Ge4", "Li3Ga2", "Li2Ga", "Li3B14",
        "Li2MgSi", "Li2MgGe", "Li2MgSn", "Li2AgSb", "Li2AgIn", "Li2ZnSn", "Li2CuSn",
    ]

    skip_els = {"Ce", "Er", "Ho", "Yb", "Fe", "V", "Nb", "Ta", "Hf", "Cr", "Mn", "Co", "Ni"}
    fetched = []
    seen_red = set(already)

    for f in candidates:
        red = canonical_alpha_reduced(f)
        if red in seen_red:
            continue
        flt = urllib.parse.quote(f'chemical_formula_reduced="{red}"')
        url = f"https://optimade.materialsproject.org/v1/structures?filter={flt}&page_limit=5"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SEI-Wave7-Broad/1.0"})
            with urllib.request.urlopen(req, timeout=12) as resp:
                data = json.loads(resp.read().decode("utf-8")).get("data", [])
            valid = []
            for d in data:
                attr = d["attributes"]
                ns = attr.get("nsites", 999)
                els = set(attr.get("elements", []))
                if ns <= 32 and "Li" in els and not (els & skip_els):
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
            write_simple_cif(cifs_w7 / cif_name, cell, species, frac, label)
            els_sorted = sorted(set(species))
            p40_ready = set(els_sorted).issubset({"Li", "F", "O", "N", "P", "S", "Ag"})
            seen_red.add(red)
            fetched.append({
                "formula": f, "label": label, "mp_id": mp_id, "nsites": ns,
                "elements": els_sorted, "p40_paw_ready": p40_ready, "cif_file": cif_name,
            })
            print(f"[WAVE7] {f:10s} | {mp_id:10s} | nsites={ns:2d} | p40={str(p40_ready):5s} | els={els_sorted}", flush=True)
        except Exception as e:
            print(f"[SKIP]  {f:10s} | {e}", flush=True)

    fetched.sort(key=lambda x: (x["nsites"], x["formula"]))
    (w5 / "wave7_broad_li_sei_manifest.json").write_text(
        json.dumps({"total_fetched": len(fetched), "structures": fetched}, indent=2), encoding="utf-8"
    )
    print(f"\nDONE: Fetched {len(fetched)} new lithium-containing solid-state crystalline SEI structures (nsites <= 32)!")


if __name__ == "__main__":
    main()
