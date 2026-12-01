#!/usr/bin/env python3
"""Multi-phase fraction -> topology analysis (2026-11-28, CPU).

For each frame of a periodic-fraction probe package (LiF|Li2S and LiF|Li2O), compute:
  - per-phase atom counts + species composition (phase_id mapping inferred)
  - per-phase periodic domain count and largest-domain fraction (d_cut sensitivity 2.8/3.2 A)
  - along-normal coverage: per-phase connectivity WITHOUT c-periodicity -> z-coverage fraction of cell
  - interface_atom_fraction from recorded interface_mask
  - cross-phase contact pair count and areal density (contacts / (a*b))
Read-only geometric analysis; no DFT.
"""
import csv, json, os
import numpy as np
from ase.io import read
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
PAIRS = [
    ("LiF_Li2S", PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz",
     PROJ + "/results/phase1_topology_fraction_analysis_20261128"),
    ("LiF_Li2O", PROJ + "/results/phase1_LiF_Li2O_probe_prep_20261128/periodic_fraction_probe_LiF_Li2O_v1_20261128/geometries.extxyz",
     PROJ + "/results/phase1_topology_fraction_analysis_LiF_Li2O_20261128"),
]
DCUTS = (2.8, 3.2)


def minimg_dr(dr, cell):
    f = np.linalg.solve(cell.T, np.asarray(dr, float).T).T
    f -= np.round(f)
    return f @ cell


def neighbors_pbc(pos, cell, dcut, mask=None, nonper_axis=None):
    """Return list of (i,j) neighbor pairs with |dr|<=dcut using periodic images.
    nonper_axis: if given (0/1/2), do NOT wrap that fractional axis (raw coordinate diff)."""
    n = len(pos)
    idx = np.arange(n)
    pairs = []
    # 27 images
    for oi in (-1, 0, 1):
        for oj in (-1, 0, 1):
            for ok in (-1, 0, 1):
                if oi == 0 and oj == 0 and ok == 0:
                    continue
                shift = np.array([oi, oj, ok], float)
                if nonper_axis is not None:
                    shift[nonper_axis] = 0.0
                if (shift == 0).all():
                    continue
                # images only physically distinct along cell; exclude duplicates by only +1 shifts
                img = pos + shift @ cell
                dr = img[:, None, :] - pos[None, :, :]
                d2 = np.einsum("ijk,ijk->ij", dr, dr)
                i2, j2 = np.nonzero(d2 <= dcut * dcut)
                for a, b in zip(i2, j2):
                    if a < b or True:
                        pairs.append((a, b))
    # dedupe (symmetric; ensure i sorted)
    if pairs:
        pairs = np.array(sorted(set(tuple(sorted(p)) for p in pairs)))
    return pairs


def frame_analysis(fr, name):
    pos = np.asarray(fr.positions)
    cell = np.asarray(fr.cell[:], float)
    syms = np.array(fr.get_chemical_symbols())
    pid = np.asarray(fr.arrays.get("phase_id", np.zeros(len(fr), int)), int)
    imask = np.asarray(fr.arrays.get("interface_mask", np.zeros(len(fr), bool)))
    a, b, c = cell[0], cell[1], cell[2]
    area_ab = float(np.linalg.norm(np.cross(a, b)))
    out = {
        "case": fr.info.get("case"),
        "n_atoms": len(fr),
        "target_fraction": float(fr.info.get("target_fraction", -1)),
        "actual_fraction": float(fr.info.get("actual_fraction", -1)),
        "cell_lengths_A": [round(float(x), 4) for x in np.linalg.norm(cell, axis=1)],
        "normal_period_A": float(fr.info.get("normal_period_A", -1)),
        "interface_atom_fraction": round(float(imask.sum()) / len(fr), 6),
        "phase_ids": sorted(set(pid.tolist())),
        "phase_species": {},
        "domains": {},
        "contacts": {},
    }
    for p in sorted(set(pid.tolist())):
        m = pid == p
        sp = syms[m]
        comp = sorted({s: int((sp == s).sum()) for s in set(sp.tolist())}.items(), key=lambda x: -x[1])
        out["phase_species"][str(p)] = comp
        posp = pos[m]
        dres = {}
        for dc in DCUTS:
            pairs = neighbors_pbc(posp, cell, dc)
            ncomp = 0
            largest = 0.0
            if len(pairs):
                i, j = pairs.T
                adj = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(posp), len(posp)))
                ncomp, labels = connected_components(adj, directed=False)
                cnt = np.bincount(labels)
                largest = float(cnt.max() / len(posp))
            else:
                ncomp = len(posp)
                largest = 0.0
            # coverage along normal (c): no c-periodicity, per connected component z-span
            pairs_nc = neighbors_pbc(posp, cell, dc, nonper_axis=2)
            cov_max = 0.0
            if len(pairs_nc):
                i, j = pairs_nc.T
                adj2 = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(posp), len(posp)))
                _, lab2 = connected_components(adj2, directed=False)
                L = float(np.linalg.norm(cell[2]))
                for lbi in set(lab2.tolist()):
                    zz = posp[lab2 == lbi][:, 2]
                    cov = (zz.max() - zz.min()) / L
                    cov_max = max(cov_max, float(cov))
            else:
                cov_max = 0.0
            dres[str(dc)] = {"n_domains": int(ncomp), "largest_domain_frac": round(largest, 6),
                             "z_coverage_frac": round(cov_max, 6)}
        out["domains"][str(p)] = dres
    # cross-phase contacts (dcut 3.2)
    frac_map = {}
    frac_cross = {}
    for p in sorted(set(pid.tolist())):
        m = pid == p
        frac_map[str(p)] = pos[m]
    for dc in DCUTS:
        ncross = 0
        for ia, (pa, posa) in enumerate(frac_map.items()):
            for ib, (pb, posb) in enumerate(frac_map.items()):
                if ia >= ib:
                    continue
                n = len(posb)
                idx = np.arange(n)
                for oi in (-1, 0, 1):
                    for oj in (-1, 0, 1):
                        for ok in (-1, 0, 1):
                            shift = np.array([oi, oj, ok], float)
                            if (shift == 0).all():
                                continue
                            img = posb + shift @ cell
                            dr = img[:, None, :] - posa[None, :, :]
                            d2 = np.einsum("ijk,ijk->ij", dr, dr)
                            i2, j2 = np.nonzero(d2 <= dc * dc)
                            ncross += len(i2)
        frac_cross[str(dc)] = {"cross_phase_contact_pairs": int(ncross),
                               "contact_areal_density_1_per_A2": round(float(ncross) / area_ab, 6)}
    out["contacts"] = frac_cross
    return out


def main():
    for tag, geo, outpre in PAIRS:
        if not os.path.exists(geo):
            print("skip", tag, "missing", geo)
            continue
        frames = read(geo, index=":")
        recs = [frame_analysis(fr, tag) for fr in frames]
        os.makedirs(outpre, exist_ok=True)
        json.dump({"package": tag, "geometry": geo, "n_frames": len(recs), "frames": recs,
                   "dcuts_A": list(DCUTS),
                   "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
                  open(outpre + ".json", "w"), indent=1, sort_keys=True)
        keys = ["case", "target_fraction", "actual_fraction", "n_atoms", "interface_atom_fraction",
                "normal_period_A", "domains", "contacts"]
        with open(outpre + ".csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in recs: w.writerow(r)
        md = ["# %s fraction -> topology analysis (2026-11-28)" % tag, "",
              "Domains: periodic connectivity at d_cut; z_coverage = along-normal span/cell (c non-periodic).", "",
              "| case | frac | n_atoms | iface_frac | ph0 dom(3.2) | ph1 dom(3.2) | ph0 cov | ph1 cov | xcontact/A2 |", "|---|---|---|---|---|---|---|---|---|"]
        for r in recs:
            d0 = r["domains"].get("0", {}).get("3.2", {})
            d1 = r["domains"].get("1", {}).get("3.2", {})
            md.append("| %s | %.3f | %d | %.4f | %s | %s | %s | %s | %s |" % (
                r["case"], r["target_fraction"], r["n_atoms"], r["interface_atom_fraction"],
                d0.get("n_domains"), d1.get("n_domains"),
                d0.get("z_coverage_frac"), d1.get("z_coverage_frac"),
                r["contacts"].get("3.2", {}).get("contact_areal_density_1_per_A2")))
        open(outpre + ".md", "w").write("\n".join(md))
        for r in recs:
            print(tag, r["case"], "iface=", r["interface_atom_fraction"],
                  "dom(0/1)=", r["domains"].get("0", {}).get("3.2", {}).get("n_domains"),
                  r["domains"].get("1", {}).get("3.2", {}).get("n_domains"),
                  "contacts=", r["contacts"].get("3.2", {}).get("cross_phase_contact_pairs"))
    print("DONE")


if __name__ == "__main__":
    main()

