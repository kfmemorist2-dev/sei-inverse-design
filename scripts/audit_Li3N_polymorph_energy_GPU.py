"""Recompute comparable ideal Li3N polymorph energy differences from archived static XML."""

import argparse
import json

from audit_AgF_PBE_on_HSE_parent_shear import slurm_rows
from audit_AgF_PBE_shear_20261115 import audit_points, sha
from prepare_Li3N_polymorph_energy_GPU import ROOT, NAME


def compare(rows):
    by_case = {(r["entry"]["phase"], r["entry"]["control"]): r for r in rows}
    pairs = {}
    for control in ("reference", "cutoff", "kfine"):
        alpha, beta = (by_case[phase, control] for phase in ("alpha", "beta"))
        energies = {p["entry"]["phase"]: p["energy_e0_eV"]/p["entry"]["formula_units"] for p in (alpha, beta)}
        pairs[control] = dict(energies_e0_eV_per_Li3N=energies,
                              beta_minus_alpha_eV_per_Li3N=energies["beta"]-energies["alpha"])
    baseline = pairs["reference"]["beta_minus_alpha_eV_per_Li3N"]
    changes = {c: r["beta_minus_alpha_eV_per_Li3N"] - baseline for c, r in pairs.items() if c != "reference"}
    return dict(paired_controls=pairs, changes_from_reference_eV_per_Li3N=changes,
                passes_difference_sensitivity_4meV_per_formula=max(map(abs, changes.values())) <= .004,
                consistent_sign_across_sampled_settings=all(r["beta_minus_alpha_eV_per_Li3N"] * baseline > 0 for r in pairs.values()))


def main(collect):
    package = ROOT / "deployment" / NAME
    submission = json.loads((ROOT / "results/Li3N_polymorph_energy_GPU_submission.json").read_bytes())
    if sha((package / "manifest.json").read_bytes()) != submission["manifest_sha256"]:
        raise ValueError("Submission and frozen inputs differ")
    parent = int(submission["job"])
    state = slurm_rows(parent)
    children = state["parsed_children"]
    if set(children) != set(range(6)) or any(r["state"] != "COMPLETED" or r["exit_code"] != "0:0" for r in children.values()):
        print(json.dumps(dict(points_closed=False, **state)))
        return
    dest = ROOT / "results" / NAME
    rows = audit_points(package, dest, [children[i]["job_id"] for i in range(6)],
                        collect=collect, expected_array=parent, retain_observables=True, retain_energy_e0=True)
    analysis = dict(points_closed=True, raw_points=rows, accounting=state, **compare(rows),
                    sensitivity_scope="Independent cutoff and k-grid changes on the two frozen parent geometries.",
                    bulk_equilibrium_phase_proven=False, thermodynamic_Li_interface_stability_proven=False)
    (dest / "analysis.json").write_text(json.dumps(analysis, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(analysis["paired_controls"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--collect", action="store_true")
    main(parser.parse_args().collect)
