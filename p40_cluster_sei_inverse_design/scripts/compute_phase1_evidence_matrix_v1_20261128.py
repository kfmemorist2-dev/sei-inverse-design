#!/usr/bin/env python3
"""Phase-1 evidence matrix + pilot-level multi-objective metrics (2026-11-28, CPU analysis).

Aggregates authoritative recorded state into one matrix:
  - bulk DFT E0 (phase_bulk_DFT_P40_v1_20261106)
  - corrected frozen-ion elastic C (elastic_corrected_20261128): K_VRH, G_VRH, G/K, |dC(0.01-0.005)|
  - migration barriers (phase1_migration_surface_table CSV)
  - elastic convergence audit staging (deployment/elastic_conv_audit_v1_20261128)
  - contact/interface validation & Li/Ag reference status (recorded text)
Metrics are PILOT-level (frozen-ion 0.01 strain, 5x5x5); convergence audit and production admission pending GPU.
Writes results/phase1_evidence_matrix_20261128.{json,csv,md}.
"""
import argparse, csv, json, os
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
OUT = os.path.join(PROJ, "results/phase1_evidence_matrix_20261128")
EL = os.path.join(PROJ, "results/phase1_elastic_corrected_20261128/elastic_corrected_20261128.json")
BULK = os.path.join(PROJ, "queue/phase_bulk_DFT_P40_v1_20261106/result.json")
MIG = os.path.join(PROJ, "results/phase1_migration_evidence_20261127/phase1_migration_surface_table_20261127.csv")
AUD = os.path.join(PROJ, "deployment/elastic_conv_audit_v1_20261128")
PHASES = ["LiF", "Li2O", "Li2S", "Li3N", "Li3PO4", "Li2CO3", "AgF", "Ag2S"]
REFS = ["Li_bulk", "Ag_bulk", "Ag_surface"]


def voigt_vrh(C):
    """K_VRH, G_VRH (GPa) from symmetric 6x6 Voigt matrix (xx,yy,zz,yz,zx,xy ordering)."""
    Ct = np.array(C, float)
    Ct = (Ct + Ct.T) / 2
    S = np.linalg.inv(Ct)
    a1, a2, a3 = Ct[0, 0], Ct[1, 1], Ct[2, 2]
    b1, b2, b3 = Ct[0, 1], Ct[1, 2], Ct[0, 2]
    c1, c2, c3 = Ct[3, 3], Ct[4, 4], Ct[5, 5]
    a = (a1 + a2 + a3) / 3.0
    b = (b1 + b2 + b3) / 3.0
    c = (c1 + c2 + c3) / 3.0
    KV = (a + 2 * b) / 3.0
    GV = (a - b + 3 * c) / 5.0
    s11 = S[0, 0] + S[1, 1] + S[2, 2]
    s12 = S[0, 1] + S[1, 2] + S[0, 2]
    s44 = S[3, 3] + S[4, 4] + S[5, 5]
    KR = 1.0 / (s11 + 2 * s12)
    GR = 15.0 / (4 * s11 - 4 * s12 + 3 * s44)
    return 0.5 * (KV + KR), 0.5 * (GV + GR)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metal-dir",
                    default=os.path.join(PROJ, "results/metal_bulk_elastic_ref_20261128"),
                    help="dir with metal_<Li|Ag>_elastic_20261128.json from analyze_cubic_elastic_v1_20261128.py")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    def metal_ref(metal):
        try:
            p = os.path.join(a.metal_dir, "metal_%s_elastic_20261128.json" % metal)
            if not os.path.exists(p):
                return None
            with open(p) as f:
                rows = json.load(f)
            if not rows:
                return None
            med = lambda k: float(np.median([r[k] for r in rows if r.get(k) is not None]))
            K = med("K_voigt_GPa"); G = med("Gvrh_GPa")
            return {"K_VRH_GPa": round(K, 2), "G_VRH_GPa": round(G, 2),
                    "G_over_K": round(G / K, 4) if K else None,
                    "C44_GPa": round(med("C44_GPa"), 3),
                    "C11_C22_C33_GPa": [round(med("C11_GPa"), 2)] * 3,
                    "E_young_GPa": round(9.0 * K * G / (3.0 * K + G), 2) if (3.0 * K + G) else None,
                    "metal_mesh_count": len(rows)}
        except Exception as e:
            return {"parse_error": str(e)}
    el = json.load(open(EL))["phases"]
    bulk = json.load(open(BULK))["results"]
    bulk_by = {r["phase"]: r for r in bulk}
    mig_rows = list(csv.DictReader(open(MIG)))
    mig_bar = {}
    for r in mig_rows:
        ph = r.get("job", "").split("_")[0]
        if r.get("forward_barrier_eV") and r["force_converged"] == "True":
            fb = float(r["forward_barrier_eV"])
            key = (r["job"], ph)
            if key not in mig_bar:
                mig_bar[key] = fb
    audit_phases = sorted(d for d in os.listdir(AUD)
                          if os.path.isdir(os.path.join(AUD, d)) and d != "manifest.json")
    rows = []
    for ph in PHASES:
        r = {"phase": ph}
        # elastic corrected
        if ph in el:
            rowsC = el[ph]
            row01 = next((x for x in rowsC if abs(x.get("magnitude", 1) - 0.01) < 1e-9), rowsC[0])
            row005 = next((x for x in rowsC if abs(x.get("magnitude", 1) - 0.005) < 1e-9), None)
            C = row01.get("C_Voigt_GPa")
            r["elastic_pilot_C"] = True
            r["elastic_pilot_mag"] = row01.get("magnitude")
            r["C11_C22_C33_GPa"] = [round(float(C[0][0]), 2), round(float(C[1][1]), 2), round(float(C[2][2]), 2)]
            r["C44_GPa"] = round(float(C[3][3]), 3)
            r["max_asym_voigt_GPa"] = round(float(row01.get("max_asym_voigt_GPa", -1) or -1), 3)
            if row005 is not None:
                dC = max(abs(float(a) - float(b)) for ra, rb in zip(C, row005["C_Voigt_GPa"])
                         for a, b in zip(ra, rb))
                r["dC_0.01_vs_0.005_max_GPa"] = round(float(dC), 3)
            K, G = voigt_vrh(C)
            r["K_VRH_GPa"] = round(K, 2)
            r["G_VRH_GPa"] = round(G, 2)
            r["G_over_K"] = round(G / K, 4) if K != 0 else None
            r["elastic_flag"] = "AgF_C44_negative" if (ph == "AgF" and float(C[3][3]) < 0) else "ok"
        else:
            r["elastic_pilot_C"] = False
            r["elastic_flag"] = "missing"
        r["elastic_audit_staged"] = ph in audit_phases
        # bulk DFT
        if ph in bulk_by:
            b = bulk_by[ph]
            r["bulk_natoms"] = b["natoms"]
            r["bulk_E0_per_atom_eV"] = round(b["energy_eV"] / b["natoms"], 6)
            r["bulk_maxF_eV_A"] = b.get("max_force_eV_A")
        else:
            r["bulk_natoms"] = None
            r["bulk_E0_per_atom_eV"] = None
        # migration
        hits = [v for (j, p), v in mig_bar.items() if p == ph]
        r["migration_barriers_eV"] = sorted(set(round(v, 6) for v in hits)) if hits else []
        r["migration_recorded"] = bool(hits) or (ph == "Li3PO4")
        r["migration_note"] = ("staged_GPU_Li3PO4_NEB" if ph == "Li3PO4" else
                               ("excluded_no_C_PAW" if ph == "Li2CO3" else
                                ("no_Li_vacancy_LVM_scope" if ph in ("AgF", "Ag2S") else "")))
        # contact stability status (recorded text from migration evidence md)
        r["contact_validation_status"] = ("production_admission_pending_k_and_vacuum_audits" if ph in
                                          ("LiF", "Li2O", "Li2S", "Li3N", "Li3PO4") else "not_applicable_yet")
        rows.append(r)
    # references
    li_ref = metal_ref("Li")
    li_ok = bool(li_ref) and "parse_error" not in li_ref
    rows.append({"phase": "Li_bulk", "elastic_pilot_C": False,
                 "elastic_flag": "ok" if li_ok else "missing",
                 "elastic_audit_staged": False, "bulk_natoms": None, "bulk_E0_per_atom_eV": None,
                 "migration_recorded": False,
                 "migration_note": "Li_metal_elastic_ref_recorded" if li_ok else "Li_metal_reference_needed",
                 "contact_validation_status": "elastic_ref_recorded_v1_20261128" if li_ok else "reference_pending",
                 **(li_ref if li_ok else {})})
    ag_ref = metal_ref("Ag")
    ag_ok = bool(ag_ref) and "parse_error" not in ag_ref
    rows.append({"phase": "Ag_bulk", "elastic_pilot_C": False,
                 "elastic_flag": "ok" if ag_ok else "missing",
                 "elastic_audit_staged": False, "bulk_natoms": None, "bulk_E0_per_atom_eV": None,
                 "migration_recorded": False, "migration_note": "",
                 "contact_validation_status": "Ag_elastic_ref_recorded_v1_20261128" if ag_ok else "Ag_surface ref recorded; surface-energy audit pending",
                 **(ag_ref if ag_ok else {})})
    doc = {
        "scope": "Pilot-level Phase-1 evidence matrix; elastic values from 2026-11-06 frozen-ion pilots "
                 "(corrected 2026-11-28); NOT production-admitted; convergence audit + HSE06 + NEB on GPU pending",
        "phases": rows,
        "elastic_audit_deployment_phases": audit_phases,
        "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
    }
    json.dump(doc, open(OUT + ".json", "w"), indent=1, sort_keys=True)
    # CSV
    keys = ["phase", "elastic_pilot_C", "elastic_audit_staged", "K_VRH_GPa", "G_VRH_GPa", "G_over_K",
            "C44_GPa", "dC_0.01_vs_0.005_max_GPa", "elastic_flag", "bulk_natoms", "bulk_E0_per_atom_eV",
            "migration_barriers_eV", "migration_note", "contact_validation_status"]
    with open(OUT + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    md = ["# Phase-1 evidence matrix (pilot-level, 2026-11-28)", "",
          "Elastic data = corrected 2026-11-06 frozen-ion pilots (mag 0.005/0.01, 5x5x5). "
          "K_VRH/G_VRH from Voigt-Reuss-Hill. Production admission pending elastic-convergence audit (GPU).", "",
          "| phase | C_shape C44 | K GPa | G GPa | G/K | dC | bulk E0/atom eV | barrier eV | status |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            r["phase"], (r.get("C44_GPa") if r.get("C44_GPa") is not None else "-"),
            (r.get("K_VRH_GPa") if r.get("K_VRH_GPa") is not None else "-"),
            (r.get("G_VRH_GPa") if r.get("G_VRH_GPa") is not None else "-"),
            (r.get("G_over_K") if r.get("G_over_K") is not None else "-"),
            (r.get("dC_0.01_vs_0.005_max_GPa") if r.get("dC_0.01_vs_0.005_max_GPa") is not None else "-"),
            (r.get("bulk_E0_per_atom_eV") if r.get("bulk_E0_per_atom_eV") is not None else "-"),
            (",".join(map(str, r.get("migration_barriers_eV", []))) or "-"),
            (r.get("migration_note") or "") + " | " + r.get("contact_validation_status", "")))
    open(OUT + ".md", "w").write("\n".join(md))
    for r in rows:
        print(r["phase"], "K=", r.get("K_VRH_GPa"), "G=", r.get("G_VRH_GPa"), "G/K=", r.get("G_over_K"),
              "dC=", r.get("dC_0.01_vs_0.005_max_GPa"), "flag=", r.get("elastic_flag"))
    print("wrote", OUT + ".json/.csv/.md")


if __name__ == "__main__":
    main()
