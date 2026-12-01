"""Translate film-model conductivity thresholds to bulk charge-diffusion targets."""

import hashlib
import json
import math
from pathlib import Path

from pymatgen.core import Structure
from scipy.constants import Boltzmann, elementary_charge


ROOT = Path(__file__).resolve().parents[1]
GRID = "results/beta_ionic_requirement_cpu_grid_v2/analysis.json"
MANIFEST = "deployment/beta_ionic_requirement_cpu_grid_v2/manifest.json"
STRUCTURE = "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"
SYMMETRY = "results/beta_Li3N_escape_arm_symmetry_v1.json"
TARGETS = "config/sei_inverse_targets_v1.json"


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def read(path):
    return json.loads((ROOT / path).read_bytes())


def threshold_quantities(sigma_s_cm, li_density_cm3, temperature_k):
    if not all(math.isfinite(value) and value > 0 for value in
               (sigma_s_cm, li_density_cm3, temperature_k)):
        raise ValueError("Expected positive conductivity, Li number density, and temperature")
    mobility = sigma_s_cm / (li_density_cm3 * elementary_charge)
    diffusion = mobility * Boltzmann * temperature_k / elementary_charge
    return dict(charge_mobility_cm2_V_s=mobility, charge_diffusivity_cm2_s=diffusion)


def main():
    grid = read(GRID)
    if grid["frozen_manifest_sha256"] != sha(MANIFEST):
        raise ValueError("Film model manifest hash mismatch")
    if read(SYMMETRY)["perfect_reference_sha256"] != sha(STRUCTURE):
        raise ValueError("Ideal β-Li3N volume reference hash mismatch")
    structure = Structure.from_file(ROOT / STRUCTURE)
    li_count = structure.composition["Li"]
    if li_count <= 0 or structure.composition.reduced_formula != "Li3N":
        raise ValueError("Invalid Li3N density reference")
    li_density = li_count / (structure.volume * 1e-24)
    temperature = read(TARGETS)["temperature_K"]
    rows = []
    for case in grid["cases"]:
        for treatment in case["treatments"]:
            sigma = treatment["beta_sigma_threshold_S_cm"]
            derived = None if sigma is None else threshold_quantities(sigma, li_density, temperature)
            rows.append(dict(candidate=case["candidate"], source_job=case["source_job"],
                             **treatment, required_transport=derived))
    output = dict(
        scope="Design thresholds for the isotropic bulk beta input of the fixed-mask film model.",
        diffusivity_convention="Collective Li charge diffusivity per ideal Li site. Use a conductivity or total-Li-displacement collective result at the stated temperature, retaining ion correlations. Tracer diffusion and single-vacancy diffusion are different observables.",
        coefficient="sigma = n_Li * e^2 * D_sigma / (k_B * T)",
        source_hashes={name: sha(name) for name in (GRID, MANIFEST, STRUCTURE, SYMMETRY, TARGETS)},
        source_slurm_array=grid["source_array"],
        temperature_K=temperature,
        ideal_supercell_volume_A3=structure.volume,
        ideal_supercell_Li_count=li_count,
        ideal_Li_number_density_cm3=li_density,
        film_ASR_budget_ohm_cm2=grid["film_ASR_budget_ohm_cm2"],
        properties_admitted=False,
        treatments=rows,
    )
    path = ROOT / "results/beta_charge_diffusion_requirements_v1.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
