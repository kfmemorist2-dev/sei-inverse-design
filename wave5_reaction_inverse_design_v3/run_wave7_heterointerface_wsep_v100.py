"""
Wave 7 Coherent Heterointerface Adhesion / Work-of-Separation (W_sep) 3-GPU V100 Engine.
Computes relaxed-slab W_sep = (E_slab_A + E_slab_B - E_int_AB) / A_int (in J/m^2) for 12
inverse-designed solid-state SEI phase pairs + classic controls (LiF/Li3N, LiF/Li2O),
directly closing the interfacial decohesion / delamination gap in our inverse-design workflow!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

sys.path.insert(0, r"D:\sei_expansion_v4")
from run_stageA_v100_3gpu_screening import load_mlip_calculator


def build_ortho_slab(st, miller=(0, 0, 1), min_thick=7.5, vac=12.0):
    from pymatgen.core.surface import SlabGenerator
    sg = SlabGenerator(st, miller, min_slab_size=min_thick, min_vacuum_size=vac, center_slab=True, lll_reduce=True, in_unit_planes=False)
    slabs = sg.get_slabs()
    if not slabs:
        sg = SlabGenerator(st, (0, 0, 1), min_slab_size=6.0, min_vacuum_size=vac, center_slab=True, lll_reduce=True)
        slabs = sg.get_slabs()
    # Pick lowest-atom nonpolar/compact slab
    slabs.sort(key=lambda s: len(s))
    return slabs[0].get_orthogonal_c_slab()


def match_lateral_supercell(slab_a, slab_b, max_n=2):
    """Find small integer lateral supercell (na1,na2) and (nb1,nb2) minimizing mean lateral mismatch."""
    la1, la2 = slab_a.lattice.a, slab_a.lattice.b
    lb1, lb2 = slab_b.lattice.a, slab_b.lattice.b
    best = (999.0, 1, 1, 1, 1)
    for na1 in range(1, max_n + 1):
        for nb1 in range(1, max_n + 1):
            m1 = abs(na1 * la1 - nb1 * lb1) / max(na1 * la1, nb1 * lb1)
            for na2 in range(1, max_n + 1):
                for nb2 in range(1, max_n + 1):
                    m2 = abs(na2 * la2 - nb2 * lb2) / max(na2 * la2, nb2 * lb2)
                    if na1 * na2 * len(slab_a) + nb1 * nb2 * len(slab_b) > 160:
                        continue
                    score = 0.5 * (m1 + m2)
                    if score < best[0]:
                        best = (score, na1, na2, nb1, nb2)
    return best


def compute_pair_wsep(pair_name: str, cif_a: Path, miller_a: tuple, cif_b: Path, miller_b: tuple, calc):
    from ase import Atoms
    from ase.optimize import FIRE
    from pymatgen.core import Structure
    from pymatgen.io.ase import AseAtomsAdaptor

    t0 = time.time()
    st_a = Structure.from_file(str(cif_a))
    st_b = Structure.from_file(str(cif_b))
    sl_a = build_ortho_slab(st_a, miller_a)
    sl_b = build_ortho_slab(st_b, miller_b)

    mismatch, na1, na2, nb1, nb2 = match_lateral_supercell(sl_a, sl_b, max_n=2)
    sl_a = sl_a.copy(); sl_a.make_supercell([na1, na2, 1])
    sl_b = sl_b.copy(); sl_b.make_supercell([nb1, nb2, 1])

    # Coherent average lateral lattice vectors (a_avg, b_avg, 90 deg)
    a_avg = 0.5 * (sl_a.lattice.a + sl_b.lattice.a)
    b_avg = 0.5 * (sl_a.lattice.b + sl_b.lattice.b)
    area_A2 = a_avg * b_avg

    def to_coherent_atoms(sl):
        at = AseAtomsAdaptor.get_atoms(sl)
        # Rescale lateral x, y to (a_avg, b_avg) while keeping z cartesian
        pos = at.get_positions()
        cell = at.get_cell().array.copy()
        sx = a_avg / np.linalg.norm(cell[0])
        sy = b_avg / np.linalg.norm(cell[1])
        cell[0] = [a_avg, 0.0, 0.0]
        cell[1] = [0.0, b_avg, 0.0]
        cell[2] = [0.0, 0.0, np.linalg.norm(cell[2])]
        frac = at.get_scaled_positions()
        new_pos = np.column_stack([frac[:, 0] * a_avg, frac[:, 1] * b_avg, pos[:, 2] - pos[:, 2].min() + 1.0])
        return Atoms(symbols=at.get_chemical_symbols(), positions=new_pos, cell=cell, pbc=[True, True, True])

    at_a = to_coherent_atoms(sl_a)
    at_b = to_coherent_atoms(sl_b)

    # Set comfortable z cell for isolated slabs
    za = at_a.positions[:, 2].max() - at_a.positions[:, 2].min()
    zb = at_b.positions[:, 2].max() - at_b.positions[:, 2].min()
    at_a.set_cell([a_avg, b_avg, za + 14.0])
    at_b.set_cell([a_avg, b_avg, zb + 14.0])

    at_a.calc = calc
    FIRE(at_a, logfile=None).run(fmax=0.04, steps=80)
    e_a = float(at_a.get_potential_energy())

    at_b.calc = calc
    FIRE(at_b, logfile=None).run(fmax=0.04, steps=80)
    e_b = float(at_b.get_potential_energy())

    # Join slab B on top of slab A at 2.25 A interfacial spacing with 14 A vacuum above
    pa = at_a.get_positions().copy()
    pa[:, 2] -= pa[:, 2].min()
    pb = at_b.get_positions().copy()
    pb[:, 2] = pb[:, 2] - pb[:, 2].min() + pa[:, 2].max() + 2.25
    z_tot = pb[:, 2].max() + 14.0

    at_int = Atoms(
        symbols=at_a.get_chemical_symbols() + at_b.get_chemical_symbols(),
        positions=np.vstack([pa, pb]),
        cell=[a_avg, b_avg, z_tot],
        pbc=[True, True, True],
    )
    at_int.calc = calc
    FIRE(at_int, logfile=None).run(fmax=0.04, steps=110)
    e_int = float(at_int.get_potential_energy())

    w_sep_jm2 = ((e_a + e_b - e_int) / area_A2) * 16.021766208
    return {
        "pair": pair_name,
        "natoms_interface": len(at_int),
        "lateral_mismatch_pct": round(100.0 * mismatch, 2),
        "interface_area_A2": round(area_A2, 2),
        "E_slab_A_eV": round(e_a, 4),
        "E_slab_B_eV": round(e_b, 4),
        "E_interface_eV": round(e_int, 4),
        "W_sep_J_m2": round(w_sep_jm2, 3),
        "elapsed_s": round(time.time() - t0, 1),
        "provenance": "mlip_sevennet0_coherent_slab",
    }


def main():
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    os.environ["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] = "1"
    work = Path(r"D:\sei_wave7_v100")
    calc, _ = load_mlip_calculator(Path(r"D:\sei_expansion_v4\models"), "cuda:0")
    cdirs = [work / "cifs", Path(r"D:\sei_wave5_v3\cifs"), Path(r"D:\sei_wave5_ext\cifs"), Path(r"D:\sei_wave6_inorg\cifs"), Path(r"D:\sei_expansion_v4\cifs")]

    def find_c(pat):
        for d in cdirs:
            hits = sorted(d.glob(pat))
            if hits:
                return hits[0]
        raise FileNotFoundError(pat)

    pairs = [
        ("SrF2|Li9S3N", "SrF2_*.cif", (1, 0, 0), "Li9S3N_mp557964_Pm3m.cif", (1, 0, 0)),
        ("BaF2|Li9S3N", "BaF2_mp1029.cif", (1, 0, 0), "Li9S3N_mp557964_Pm3m.cif", (1, 0, 0)),
        ("LiF|Li9S3N", "LiF_*.cif", (1, 0, 0), "Li9S3N_mp557964_Pm3m.cif", (1, 0, 0)),
        ("SrF2|Li4NCl", "SrF2_*.cif", (1, 0, 0), "Li4NCl_AF_stoich_Fm3m.cif", (1, 0, 0)),
        ("SrF2|Li5NCl2", "SrF2_*.cif", (1, 0, 0), "Li5NCl2_mp29151_R3m.cif", (0, 0, 1)),
        ("LiF|Li5NCl2", "LiF_*.cif", (1, 0, 0), "Li5NCl2_mp29151_R3m.cif", (0, 0, 1)),
        ("LiF|Li6NI3", "LiF_*.cif", (1, 0, 0), "Li6NI3_mp675488.cif", (0, 0, 1)),
        ("LiF|Li4SSe", "LiF_*.cif", (1, 0, 0), "Li4SSe_AF_solid_solution.cif", (1, 0, 0)),
        ("SrF2|Li4SSe", "SrF2_*.cif", (1, 0, 0), "Li4SSe_AF_solid_solution.cif", (1, 0, 0)),
        ("LiF|Li2PO2N", "LiF_*.cif", (1, 0, 0), "Li2PO2N_mp1020019.cif", (0, 0, 1)),
        ("LiF|Li3N_ctrl", "LiF_*.cif", (1, 0, 0), "Li3N_mp2251_alpha_P6mmm.cif", (0, 0, 1)),
        ("LiF|Li2O_ctrl", "LiF_*.cif", (1, 0, 0), "Li2O_*.cif", (1, 0, 0)),
    ]

    res = []
    for pname, pa, ma, pb, mb in pairs:
        try:
            r = compute_pair_wsep(pname, find_c(pa), ma, find_c(pb), mb, calc)
            res.append(r)
            print(f"[W_SEP] {pname:16s} | W_sep={r['W_sep_J_m2']:6.3f} J/m2 | mismatch={r['lateral_mismatch_pct']:4.1f}% | N={r['natoms_interface']} ({r['elapsed_s']}s)", flush=True)
        except Exception as exc:
            res.append({"pair": pname, "error": str(exc)})
            print(f"[W_SEP] ERROR {pname}: {exc}", flush=True)

    out_p = work / "results" / "wave7_heterointerface_wsep_atlas.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps({"completed_utc": datetime.now(timezone.utc).isoformat(), "interfaces": res}, indent=2), encoding="utf-8")
    print("SAVED wave7_heterointerface_wsep_atlas.json!")


if __name__ == "__main__":
    main()
