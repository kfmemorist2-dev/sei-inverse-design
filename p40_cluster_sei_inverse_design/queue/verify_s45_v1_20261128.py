#!/usr/bin/env python3
"""One-off verification for S4/S5 regen-driver wiring (2026-11-28). RUN VIA SLURM ONLY.
A) default evidence matrix must reproduce recorded artifact modulo created_utc
B) --metal-dir fills Li_bulk/Ag_bulk elastic rows (synthetic mesh data; discarded after)
C) consolidate_li3po4 exits 2 with LI3PO4_ROW_MISSING (GPU NEB pending)
D) regen driver --check-only RC=0 with new S4/S5 gates
"""
import json, os, shutil, subprocess

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
PY = PROJ + "/runtime/p40_CPU_portable_v1_20261105/bin/python3"
EV = PROJ + "/results/phase1_evidence_matrix_20261128"


def run(*a):
    return subprocess.run([PY] + list(a), capture_output=True, text=True)


# save original artifact
orig = json.load(open(EV + ".json"))
for ext in ("json", "csv", "md"):
    shutil.copy(EV + "." + ext, "/tmp/evmat_orig.%s" % ext)

# --- B) synthetic metal ref smoke test ---
sdir = "/tmp/synth_metal"
os.makedirs(sdir, exist_ok=True)
for m, e0, k, g in (("Li", -1.90, 14.0, 8.0), ("Ag", -3.10, 90.0, 30.0)):
    rows = [
        {"metal": m, "mesh": "mesh_7_7_7", "E0_eV": e0, "C11_GPa": 15.0 if m == "Li" else 124.0,
         "C12_GPa": 12.0 if m == "Li" else 94.0, "C44_GPa": 11.0 if m == "Li" else 46.0,
         "K_voigt_GPa": k, "Gvrh_GPa": g},
        {"metal": m, "mesh": "mesh_9_9_9", "E0_eV": e0, "C11_GPa": 16.0 if m == "Li" else 126.0,
         "C12_GPa": 12.5 if m == "Li" else 95.0, "C44_GPa": 11.5 if m == "Li" else 47.0,
         "K_voigt_GPa": k + 1.0, "Gvrh_GPa": g + 0.5},
    ]
    json.dump(rows, open("%s/metal_%s_elastic_20261128.json" % (sdir, m), "w"))
r = run("scripts/compute_phase1_evidence_matrix_v1_20261128.py", "--metal-dir", sdir)
assert r.returncode == 0, r.stderr
ev = json.load(open(EV + ".json"))
li = [x for x in ev["phases"] if x["phase"] == "Li_bulk"][0]
ag = [x for x in ev["phases"] if x["phase"] == "Ag_bulk"][0]
assert li["elastic_flag"] == "ok" and li.get("K_VRH_GPa") in (14.0, 14.5), li
assert ag["elastic_flag"] == "ok" and ag.get("C44_GPa") in (46.0, 46.5), ag
print("METAL_REF_FILL_OK Li K=%.2f G/K=%.4f | Ag C44=%.2f E=%.2f" % (
    li["K_VRH_GPa"], li["G_over_K"], ag["C44_GPa"], ag.get("E_young_GPa") or -1))

# --- A) default reproduction (modulo created_utc) ---
r = run("scripts/compute_phase1_evidence_matrix_v1_20261128.py")
assert r.returncode == 0, r.stderr
new = json.load(open(EV + ".json"))


def norm(d):
    d = dict(d)
    d.pop("created_utc", None)
    return d


assert norm(new) == norm(orig), "default run differs from recorded artifact"
json.dump(orig, open(EV + ".json", "w"), indent=1, sort_keys=True)
print("EVMAT_DEFAULT_IDENTICAL (minus created_utc); original artifact restored")

# --- C) Li3PO4 gate ---
r = run("scripts/consolidate_li3po4_neb_ea_v1_20261128.py")
assert r.returncode == 2 and "LI3PO4_ROW_MISSING" in r.stdout, (r.returncode, r.stdout)
print("LI3PO4_GATE_OK (exit 2 = GPU NEB pending)")

# --- D) driver --check-only ---
r = subprocess.run(["bash", PROJ + "/deployment/regen_production_candidateset_v1_20261128.sh", "--check-only"],
                   capture_output=True, text=True)
print(r.stdout[-2500:])
assert r.returncode == 0, (r.returncode, r.stderr[-2000:])
print("DRIVER_CHECK_OK")
print("VERIFY_S45_ALL_OK")
