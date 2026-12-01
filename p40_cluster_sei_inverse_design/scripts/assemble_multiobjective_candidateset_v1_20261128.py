#!/usr/bin/env python3
"""Assemble the Phase-1 multi-objective candidate set (2026-11-28).

Final deliverable stage: combines the screening shortlist (stiffness K, ductility K/G,
transport 1/Ea, insulation gap with caveats) with validated multiphase topology/fraction
analyses (LiF|Li2S, LiF|Li2O) into one auditable candidate set.

Candidate admission (per axis, all must be available):
  - stiffness:  K_VRH_GPa present, elastic_flag == 'ok'
  - ductility:  G_VRH_GPa present (K/G derived)
  - transport:  migration_Ea_min_eV is not None
  - insulation: gap_eV is not None AND gap_caveat is None AND gap_eV >= min_gap_eV
Candidates are ranked by the screening score (weights from the screening run) and each
axis component is reported. Topology: per target fraction, aggregating 3 registries,
interface_atom_fraction, cross-phase contact areal density (d_cut 3.2 / 2.8) and
per-phase z_coverage / largest_domain_frac; "percolating" fractions are those where both
phases have a single dominant spanning domain at d_cut 3.2 (largest_domain_frac >= 0.99).

Labels are inherited from the screening run: PILOT unless the production regen driver
(S7) produced the input. No literature values; raw recorded outputs only.
"""
import argparse, csv, hashlib, json, os
from datetime import datetime, timezone

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
RES = os.path.join(PROJ, "results")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def med(xs):
    xs = sorted(xs)
    n = len(xs)
    return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def fraction_topology(path, name):
    d = json.load(open(path))
    frames = d["frames"]
    by_frac = {}
    for fr in frames:
        tf = fr.get("target_fraction")
        by_frac.setdefault(tf, []).append(fr)
    rows = []
    for tf in sorted(by_frac):
        frs = by_frac[tf]
        d32 = [f["contacts"]["3.2"]["contact_areal_density_1_per_A2"] for f in frs if "3.2" in f.get("contacts", {})]
        d28 = [f["contacts"]["2.8"]["contact_areal_density_1_per_A2"] for f in frs if "2.8" in f.get("contacts", {})]
        iface = [f["interface_atom_fraction"] for f in frs]
        # domains per phase id (0 = ph0, 1 = ph1)
        cov0 = [f["domains"]["0"]["3.2"]["z_coverage_frac"] for f in frs if "0" in f.get("domains", {})]
        cov1 = [f["domains"]["1"]["3.2"]["z_coverage_frac"] for f in frs if "1" in f.get("domains", {})]
        dom0 = [f["domains"]["0"]["3.2"]["largest_domain_frac"] for f in frs if "0" in f.get("domains", {})]
        dom1 = [f["domains"]["1"]["3.2"]["largest_domain_frac"] for f in frs if "1" in f.get("domains", {})]
        percolating = bool(dom0 and dom1 and min(med(dom0), med(dom1)) >= 0.99)
        rows.append({
            "target_fraction": tf,
            "n_frames": len(frs),
            "interface_atom_fraction": round(med(iface), 4),
            "contact_areal_density_3p2_A2": round(med(d32), 6) if d32 else None,
            "contact_areal_density_2p8_A2": round(med(d28), 6) if d28 else None,
            "ph0_z_coverage": round(med(cov0), 4) if cov0 else None,
            "ph1_z_coverage": round(med(cov1), 4) if cov1 else None,
            "ph0_largest_domain_frac": round(med(dom0), 4) if dom0 else None,
            "ph1_largest_domain_frac": round(med(dom1), 4) if dom1 else None,
            "percolating_3p2": percolating,
        })
    return {"name": name, "path": path, "sha256": sha256_file(path),
            "dcuts_A": d.get("dcuts_A"), "frames": rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--screening",
                    default=os.path.join(RES, "phase1_multiobjective_screening_production_20261128.json"))
    ap.add_argument("--fraction-li2s",
                    default=os.path.join(RES, "phase1_topology_fraction_analysis_20261128.json"))
    ap.add_argument("--fraction-li2o",
                    default=os.path.join(RES, "phase1_topology_fraction_analysis_LiF_Li2O_20261128.json"))
    ap.add_argument("--min-gap-eV", type=float, default=1.0,
                    help="insulation admission floor for the candidate set (flag-only, non-blocking)")
    ap.add_argument("--out", default=os.path.join(RES, "phase1_multiobjective_candidateset_20261128"))
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()

    for p in (a.screening, a.fraction_li2s, a.fraction_li2o):
        if not os.path.exists(p):
            print("MISSING_INPUT %s" % p)
            if a.check_only:
                continue
            raise SystemExit(3)

    sc = json.load(open(a.screening))
    rows = sc["rows"]
    cands = []
    for r in rows:
        if not r.get("scored"):
            continue
        elastic_ok = r.get("elastic_flag") == "ok"
        has_K = r.get("K_VRH_GPa") is not None
        has_G = r.get("G_VRH_GPa") is not None
        has_Ea = r.get("migration_Ea_min_eV") is not None
        gap_ok = r.get("gap_eV") is not None and r.get("gap_caveat") is None
        below = bool(gap_ok) and r["gap_eV"] < a.min_gap_eV
        admitted = elastic_ok and has_K and has_G and has_Ea and gap_ok and not below
        cands.append({
            "phase": r["phase"], "score": r.get("score"),
            "K_VRH_GPa": r.get("K_VRH_GPa"), "G_VRH_GPa": r.get("G_VRH_GPa"),
            "ductility_K_over_G": r.get("ductility_K_over_G"),
            "migration_Ea_min_eV": r.get("migration_Ea_min_eV"),
            "gap_eV": r.get("gap_eV"), "gap_spread_eV": r.get("gap_spread_eV"),
            "elastic_flag": r.get("elastic_flag"), "gap_caveat": r.get("gap_caveat"),
            "score_components": r.get("score_components"),
            "axes_available": {"stiffness": has_K and elastic_ok, "ductility": has_G,
                               "transport": has_Ea, "insulation": gap_ok},
            "below_min_gap_eV": below,
            "admitted": admitted,
        })
    cands_sorted = sorted([c for c in cands if c["admitted"]], key=lambda c: -(c["score"] or 0))

    topo = {
        "LiF_Li2S": fraction_topology(a.fraction_li2s, "LiF|Li2S"),
        "LiF_Li2O": fraction_topology(a.fraction_li2o, "LiF|Li2O"),
    }

    doc = {
        "label": sc.get("label", "unknown"),
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "weights": sc.get("weights"),
        "min_gap_eV": a.min_gap_eV,
        "verdict": ("PILOT-LEVEL candidate set (not production-verified; gates pending %s)" % len(sc.get("gates_pending") or [])
                    if "pilot" in str(sc.get("label", "")).lower()
                    else "Production candidate set (post-admission)" if not sc.get("gates_pending") else
                    "Production-level components; admission gates pending"),
        "inputs": {"screening": {"path": a.screening, "sha256": sha256_file(a.screening)},
                   "fraction_LiF_Li2S": {"path": a.fraction_li2s},
                   "fraction_LiF_Li2O": {"path": a.fraction_li2o}},
        "multiobjective_candidates": cands_sorted,
        "all_axis_available_not_admitted": [c for c in sorted(cands, key=lambda c: -(c["score"] or 0))
                                            if not c["admitted"] and any(c["axes_available"].values())],
        "topology": topo,
        "gates_pending": sc.get("gates_pending") or [],
    }

    if a.check_only:
        print("CHECK_ONLY_OK screening=%s fraction_li2s=%s fraction_li2o=%s out=%s" % (
            os.path.basename(a.screening), os.path.basename(a.fraction_li2s),
            os.path.basename(a.fraction_li2o), a.out))
        print("would assemble %d candidates" % len(cands_sorted))
        return

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    json.dump(doc, open(a.out + ".json", "w"), indent=1, sort_keys=True)

    with open(a.out + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "phase", "score", "K_VRH_GPa", "G_VRH_GPa", "K_over_G",
                    "Ea_min_eV", "gap_eV", "insulation_used", "admitted"])
        for i, c in enumerate(cands_sorted, 1):
            comp = c.get("score_components") or {}
            w.writerow([i, c["phase"], c["score"], c["K_VRH_GPa"], c["G_VRH_GPa"],
                        c["ductility_K_over_G"], c["migration_Ea_min_eV"], c["gap_eV"],
                        comp.get("insulation"), c["admitted"]])

    md = ["# Phase-1 multi-objective candidate set (%s)" % doc["label"], "",
          "Verdict: %s" % doc["verdict"], "",
          "Admission (all axes available + elastic ok + gap usable >= %.1f eV)" % a.min_gap_eV,
          "| rank | phase | score | K GPa | G GPa | K/G | Ea eV | gap eV | insulation |", "|---|---|---|---|---|---|---|---|---|"]
    for i, c in enumerate(cands_sorted, 1):
        comp = c.get("score_components") or {}
        md.append("| %d | %s | %.4f | %s | %s | %s | %s | %s | %s |" % (
            i, c["phase"], c["score"] or 0, c["K_VRH_GPa"], c["G_VRH_GPa"],
            c["ductility_K_over_G"], c["migration_Ea_min_eV"], c["gap_eV"], comp.get("insulation")))
    for key, t in topo.items():
        md += ["", "## Topology %s (%s)" % (key, t["name"]),
               "dcuts: %s | frames aggregated over registries per target fraction" % (t["dcuts_A"],),
               "| frac | iface | contact3.2 /A2 | contact2.8 /A2 | ph0 cov | ph1 cov | ph0 dom | ph1 dom | percolating |",
               "|---|---|---|---|---|---|---|---|---|"]
        for fr in t["frames"]:
            md.append("| %.2f | %.4f | %s | %s | %s | %s | %s | %s | %s |" % (
                fr["target_fraction"], fr["interface_atom_fraction"],
                fr["contact_areal_density_3p2_A2"], fr["contact_areal_density_2p8_A2"],
                fr["ph0_z_coverage"], fr["ph1_z_coverage"],
                fr["ph0_largest_domain_frac"], fr["ph1_largest_domain_frac"],
                "yes" if fr["percolating_3p2"] else "no"))
    md += ["", "Admission gates:"] + ["- [ ] " + g for g in (sc.get("gates_pending") or [])]
    open(a.out + ".md", "w").write("\n".join(md) + "\n")

    print("ASSEMBLE_DONE label=%s candidates=%d gates=%d topo=%s" % (
        doc["label"], len(cands_sorted), len(doc["gates_pending"]),
        ",".join("%s:%d" % (k, len(t["frames"])) for k, t in topo.items())))
    for c in cands_sorted:
        print("  CAND %s score=%.4f K=%.2f G=%.2f Ea=%s gap=%s" % (
            c["phase"], c["score"], c["K_VRH_GPa"], c["G_VRH_GPa"],
            c["migration_Ea_min_eV"], c["gap_eV"]))
    for k, t in topo.items():
        per = [f["target_fraction"] for f in t["frames"] if f["percolating_3p2"]]
        print("  TOPO %s percolating_fracs=%s" % (k, per))


if __name__ == "__main__":
    main()
