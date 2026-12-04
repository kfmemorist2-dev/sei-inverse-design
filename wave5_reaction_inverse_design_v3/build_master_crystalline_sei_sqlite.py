"""
Integrates ALL available solid-state inorganic crystalline SEI data (zero organic phases!)
into one unified relational SQLite database (`sei_master_crystalline_wave5.sqlite`) + JSON gap summary:
  1. Original `sei_crystal_phases.sqlite` (36 formulas, DFT property observations)
  2. Live harvested `main_server` Dec 04 PAW-PBE ENCUT=650 eV records (`main_server_dec04_harvest.json`)
  3. Complete V100 `SevenNet-0` screening atlases:
     - V4 68-formula atlas (`stageA_68formulas_complete_atlas.json`)
     - Wave 5 Core 34-structure solid-solution/polymorph & grand-potential atlas
     - Wave 5 Extended 40-formula atlas (`results/extended_40/`)
Strictly maintains provenance separation (`dft_vasp_pbe_650eV` vs `mlip_sevennet0_prescreened`)
and outputs an exact quantitative readiness & missing-data audit for inverse SEI design.
"""
from __future__ import annotations

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    db_path = w5 / "sei_master_crystalline_wave5.sqlite"
    if db_path.exists():
        db_path.unlink()

    con = sqlite3.connect(str(db_path))
    cur = con.cursor()
    cur.executescript("""
    CREATE TABLE crystalline_phases (
        phase_key TEXT PRIMARY KEY,
        formula TEXT NOT NULL,
        reduced_formula TEXT,
        source_campaign TEXT,
        nsites INTEGER,
        has_dft_relax INTEGER DEFAULT 0,
        has_dft_electronic INTEGER DEFAULT 0,
        has_dft_elastic INTEGER DEFAULT 0,
        has_dft_neb INTEGER DEFAULT 0,
        has_mlip_elastic INTEGER DEFAULT 0,
        has_mlip_neb INTEGER DEFAULT 0,
        admission_class TEXT
    );
    CREATE TABLE dft_pbe_records (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        formula TEXT,
        label TEXT,
        batch TEXT,
        job TEXT,
        atoms INTEGER,
        converged_ok INTEGER,
        requires_review TEXT,
        relax_energy_eV REAL,
        relax_force_eV_A REAL,
        relax_stress_GPa REAL,
        electronic_energy_eV REAL,
        has_elastic INTEGER,
        paw_sha256 TEXT,
        provenance TEXT DEFAULT 'dft_vasp_pbe_650eV'
    );
    CREATE TABLE mlip_sevennet_records (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        wave TEXT,
        label TEXT,
        formula TEXT,
        reduced_formula TEXT,
        E_per_atom_eV REAL,
        E_VRH_GPa REAL,
        B_VRH_GPa REAL,
        G_VRH_GPa REAL,
        Pugh_B_over_G REAL,
        A_U REAL,
        Born_stable INTEGER,
        HNF_rank_3p85A INTEGER,
        MLIP_NEB_Em_eV REAL,
        V_red_V REAL,
        V_ox_V REAL,
        dPhi_0V_eV_atom REAL,
        metallic_vol_pct REAL,
        admission_class TEXT,
        provenance TEXT DEFAULT 'mlip_sevennet0_prescreened'
    );
    """)

    # 1. Load harvested main_server PAW-PBE records (prefer latest Dec 05 full harvest)
    ms_dec05 = w5 / "results" / "main_server_dec05_full_dft_harvest.json"
    ms_path = ms_dec05 if ms_dec05.exists() else (w5 / "results" / "main_server_dec04_harvest.json")
    ms_recs = json.loads(ms_path.read_text(encoding="utf-8-sig"))
    dft_ok_formulas = set()
    dft_el_formulas = set()
    for r in ms_recs:
        f = r.get("formula") or "UNKNOWN"
        ok = 1 if r.get("ok") else 0
        has_el = 1 if (r.get("has_elastic") or "elastic" in (r.get("batch") or "")) and ok else 0
        if ok:
            dft_ok_formulas.add(f)
        if has_el:
            dft_el_formulas.add(f)
        paw_s = r.get("paw_sha256")
        if isinstance(paw_s, (dict, list)):
            paw_s = json.dumps(paw_s)
        rev_s = r.get("requires_review")
        if isinstance(rev_s, (dict, list)):
            rev_s = json.dumps(rev_s)
        cur.execute(
            "INSERT INTO dft_pbe_records (formula,label,batch,job,atoms,converged_ok,requires_review,relax_energy_eV,relax_force_eV_A,relax_stress_GPa,electronic_energy_eV,has_elastic,paw_sha256) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (f, r.get("label"), r.get("batch"), r.get("job"), r.get("atoms"), ok, rev_s,
             r.get("relax_energy_eV"), r.get("relax_force_eV_A"), r.get("relax_stress_GPa"),
             r.get("electronic_energy_eV"), has_el, paw_s),
        )

    # 2. Load original SQLite DFT elastic/NEB formulas
    orig_sq = sqlite3.connect(r"d:\博士课题\SEI\SEI-Inverse-Design-Reproducibility\data\sei_crystal_phases.sqlite")
    orig_dft_cij = set()
    orig_dft_neb = set()
    for f, q in orig_sq.execute("""
        SELECT DISTINCT sp.formula, po.quantity
        FROM single_phase sp
        JOIN calculation_record cr ON cr.single_phase_id = sp.id
        JOIN property_observation po ON po.calculation_id = cr.id
    """).fetchall():
        if q == "Cij":
            orig_dft_cij.add(f)
        if "barrier" in q:
            orig_dft_neb.add(f)
    orig_sq.close()
    dft_el_formulas |= orig_dft_cij

    # 3. Load all V100 SevenNet-0 atlases (V4 68 + Wave 5 Core + Wave 5 Extended 40)
    mlip_formulas = set()
    mlip_elastic_formulas = set()
    mlip_neb_formulas = set()
    seen_mlip_labels = set()

    def ingest_gp_atlas(path: Path, wave_tag: str):
        d = json.loads(path.read_text(encoding="utf-8"))
        for x in d.get("grand_potential_and_3class_atlas", []):
            lbl = x["label"]
            if lbl in seen_mlip_labels:
                continue
            seen_mlip_labels.add(lbl)
            f = x["formula"]
            el = x.get("elastic") or {}
            gp = x.get("grand_potential_open_Li") or {}
            mlip_formulas.add(f)
            if el.get("Born_stable"):
                mlip_elastic_formulas.add(f)
            if x.get("MLIP_NEB_Em_eV") is not None:
                mlip_neb_formulas.add(f)
            cur.execute(
                "INSERT INTO mlip_sevennet_records (wave,label,formula,reduced_formula,E_per_atom_eV,E_VRH_GPa,B_VRH_GPa,G_VRH_GPa,Pugh_B_over_G,A_U,Born_stable,HNF_rank_3p85A,MLIP_NEB_Em_eV,V_red_V,V_ox_V,dPhi_0V_eV_atom,metallic_vol_pct,admission_class) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (wave_tag, lbl, f, x.get("reduced_formula"), x.get("E_per_atom_eV"),
                 el.get("E_VRH_GPa"), el.get("B_VRH_GPa"), el.get("G_VRH_GPa"),
                 el.get("Pugh_B_over_G"), el.get("A_U"), 1 if el.get("Born_stable") else 0,
                 x.get("HNF_rank_3p85A"), x.get("MLIP_NEB_Em_eV"),
                 gp.get("V_red_V_vs_Li"), gp.get("V_ox_V_vs_Li"), gp.get("dPhi_0V_eV_per_atom"),
                 gp.get("metallic_product_vol_pct"), gp.get("admission_class")),
            )

    ingest_gp_atlas(w5 / "results" / "wave5_grand_potential_and_solid_solution_atlas.json", "Wave5_Core")
    ingest_gp_atlas(w5 / "results" / "extended_40" / "wave5_grand_potential_and_solid_solution_atlas.json", "Wave5_Ext40")
    w6_atlas = w5 / "results" / "wave6_inorg_48" / "wave5_grand_potential_and_solid_solution_atlas.json"
    if w6_atlas.exists():
        ingest_gp_atlas(w6_atlas, "Wave6_Inorg48")
    w7_atlas = w5 / "results" / "wave7_li_43" / "wave5_grand_potential_and_solid_solution_atlas.json"
    if w7_atlas.exists():
        ingest_gp_atlas(w7_atlas, "Wave7_Li43")

    # Also ingest remaining V4 68-formula entries not yet in seen_mlip_labels
    v4 = json.loads(Path(r"d:\博士课题\SEI\discovery_68formulas_v4\results\stageA_68formulas_complete_atlas.json").read_text(encoding="utf-8"))
    for x in v4.get("ranked_candidates", []):
        lbl = x["label"]
        if lbl in seen_mlip_labels:
            continue
        seen_mlip_labels.add(lbl)
        el = x.get("elastic") or {}
        st = x.get("0V_Li_stability") or {}
        mlip_formulas.add(lbl)
        if el.get("Born_stable"):
            mlip_elastic_formulas.add(lbl)
        if x.get("MLIP_NEB_Em_eV") is not None:
            mlip_neb_formulas.add(lbl)
        adm = "Class_1_Intrinsically_Stable" if st.get("thermodynamically_0V_stable_vs_Li") else "Class_3_Self_Passivating_or_Reconstructive"
        cur.execute(
            "INSERT INTO mlip_sevennet_records (wave,label,formula,reduced_formula,E_per_atom_eV,E_VRH_GPa,B_VRH_GPa,G_VRH_GPa,Pugh_B_over_G,A_U,Born_stable,HNF_rank_3p85A,MLIP_NEB_Em_eV,V_red_V,V_ox_V,dPhi_0V_eV_atom,metallic_vol_pct,admission_class) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            ("V4_68", lbl, lbl, x.get("reduced_formula"), x.get("E_per_atom_eV"),
             el.get("E_VRH_GPa"), el.get("B_VRH_GPa"), el.get("G_VRH_GPa"),
             el.get("Pugh_B_over_G"), el.get("A_U"), 1 if el.get("Born_stable") else 0,
             x.get("HNF_rank_3p85A"), x.get("MLIP_NEB_Em_eV"),
             0.0 if st.get("thermodynamically_0V_stable_vs_Li") else None, None,
             st.get("dE_Li_excess_per_atom_eV"), st.get("shorting_metal_product_vol_pct"), adm),
        )

    # Populate unified crystalline_phases index across all unique formulas
    all_formulas = sorted(dft_ok_formulas | mlip_formulas | orig_dft_cij | orig_dft_neb)
    for f in all_formulas:
        cur.execute(
            "INSERT OR REPLACE INTO crystalline_phases (phase_key,formula,has_dft_relax,has_dft_electronic,has_dft_elastic,has_dft_neb,has_mlip_elastic,has_mlip_neb) VALUES (?,?,?,?,?,?,?,?)",
            (f, f, 1 if (f in dft_ok_formulas or f in orig_dft_cij) else 0,
             1 if (f in dft_ok_formulas or f in orig_dft_cij) else 0,
             1 if f in dft_el_formulas else 0,
             1 if f in orig_dft_neb else 0,
             1 if f in mlip_elastic_formulas else 0,
             1 if f in mlip_neb_formulas else 0),
        )

    con.commit()
    summary = {
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "sqlite_path": str(db_path),
        "unified_unique_inorganic_crystalline_formulas": len(all_formulas),
        "main_server_dec04_dft_records_total": len(ms_recs),
        "main_server_dec04_dft_converged_ok": sum(1 for r in ms_recs if r.get("ok")),
        "unique_formulas_with_dft_relax_and_static": len(dft_ok_formulas | orig_dft_cij),
        "unique_formulas_with_dft_elastic_Cij": len(dft_el_formulas),
        "unique_formulas_with_dft_NEB": len(orig_dft_neb),
        "unique_formulas_with_mlip_Born_stable_Cij": len(mlip_elastic_formulas),
        "unique_formulas_with_mlip_NEB_Em": len(mlip_neb_formulas),
        "total_mlip_polymorph_and_ordering_records": len(seen_mlip_labels),
    }
    (w5 / "sei_master_crystalline_wave5_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    con.close()
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
