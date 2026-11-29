"""Freeze neutral, same-cell adhesion controls for LiF/Li and beta-Li3N/Li."""

import hashlib
import json
from pathlib import Path

import numpy as np
from pymatgen.core import Structure


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/Li_metal_candidate_contacts_v2"
TEMPLATE = ROOT / "deployment/Li2O_common_core_size_GPU_v1"
CASE = "Li_metal_candidate_static_GPU_v1"
DEST = ROOT / "deployment" / CASE
ROLES = ("combined", "substrate", "film")


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    geometry = (SOURCE / "manifest.json").read_bytes()
    support = json.loads((TEMPLATE / "manifest.json").read_bytes())
    units = {p["species"]: p for p in support["PAW_metadata"]}
    for path in ("AgF_PBE_on_HSE_parent_shear_GPU_v1", "beta_Li3N_negative_direction_escape_GPU_v1_P40"):
        for p in json.loads((ROOT / "deployment" / path / "manifest.json").read_bytes())["PAW_metadata"]:
            if p["species"] in units:
                assert p["sha256"] == units[p["species"]]["sha256"]
            units[p["species"]] = p
    settings = ("ENCUT = 750\nEDIFF = 1E-8\nPREC = Accurate\nALGO = Normal\nNELM = 240\n"
                "ISMEAR = 0\nSIGMA = 0.05\nISPIN = 1\nGGA = PE\nLASPH = .TRUE.\nADDGRID = .TRUE.\n"
                "LREAL = .FALSE.\nISYM = 0\nIBRION = -1\nNSW = 0\nISIF = 2\n"
                "LDIPOL = .TRUE.\nIDIPOL = 3\nAMIN = 0.01\nNCORE = 1\nKPAR = 1\n"
                "LWAVE = .FALSE.\nLCHARG = .FALSE.\n")
    source = {row["tag"]: row["selected"][0] for row in json.loads(geometry)["cases"] if row["selected"]}
    files, cases = {}, []
    for index, (tag, mesh) in enumerate((("LiF_111_Li_110", (4, 3, 1)), ("beta_Li3N_001_Li_110", (6, 2, 1)))):
        selected = source[tag]
        structure = {}
        points = []
        for role in ROLES:
            reference = selected["inputs"][role]
            raw = (SOURCE / reference["geometry_path"]).read_bytes()
            assert sha(raw) == reference["sha256"]
            slab = Structure.from_str(raw.decode(), fmt="poscar")
            structure[role] = slab
            plane = slab.lattice.matrix
            assert np.linalg.norm(np.cross(np.cross(*plane[:2]), plane[2])) < 1e-8
            counts, ordered = np.unique([s.specie.symbol for s in slab], return_counts=True)
            assert list(counts) == list(dict.fromkeys(s.specie.symbol for s in slab))
            paw = [units["Li_sv" if element == "Li" else element] for element in counts]
            signature = [dict(element=str(element), atomspertype=int(n), valence=p["ZVAL"], pseudopotential=p["TITEL"])
                         for (element, n, p) in zip(counts, ordered, paw, strict=True)]
            electrons = int(sum(p["valence"] * p["atomspertype"] for p in signature))
            masses = [s.specie.atomic_mass for s in slab]
            dipole_z = np.average(slab.frac_coords[:, 2], weights=masses)
            folder = f"{tag}/{role}"
            files[folder + "/POSCAR"] = raw
            files[folder + "/KPOINTS"] = ("Matched Gamma slab mesh\n0\nGamma\n" +
                                         " ".join(map(str, mesh)) + "\n0 0 0\n").encode()
            files[folder + "/INCAR"] = (settings + f"NELECT = {electrons}\nDIPOL = 0.5 0.5 {dipole_z:.9f}\n").encode()
            points.append(dict(role=role, PAW=paw, signature=signature, NELECT=electrons, input_SHA256=sha(raw)))
        combined = structure["combined"]
        for part in ROLES[1:]:
            indices = selected["inputs"][part]["source_atom_indices"]
            positions = {original: i for i, original in enumerate(selected["inputs"]["combined"]["source_atom_indices"])}
            subindices = [positions[i] for i in indices]
            slab = structure[part]
            assert np.allclose(slab.lattice.matrix, combined.lattice.matrix, atol=1e-8)
            assert np.allclose(slab.frac_coords, combined.frac_coords[subindices], atol=1e-8)
        assert points[0]["NELECT"] == sum(p["NELECT"] for p in points[1:])
        cases.append(dict(index=index, case=tag, material_id=tag, points=points, kmesh=mesh,
                          area_A2=selected["area_A2"], candidate_source=selected["inputs"]["combined"]["geometry_path"]))
    for name, digest in support["files"].items():
        if "/" not in name and name.endswith(".py"):
            payload = (TEMPLATE / name).read_bytes()
            assert sha(payload) == digest
            files[name] = payload
    driver = "run_Li_metal_contact_static.py"
    files[driver] = (ROOT / "scripts" / driver).read_bytes()
    batch = (TEMPLATE / "run.sbatch").read_text().replace(TEMPLATE.name, CASE)
    batch = batch.replace("sei_Li2O_core", "sei_Li_interface").replace("Li2O_core_", "Li_contact_")
    files["run.sbatch"] = batch.replace("run_Li2S80_rotated_force_checks.py", driver).encode()
    manifest = dict(case=CASE, materials=cases, ENCUT_eV=750, EDIFF_eV=1e-8,
                    PAW_archive=support["PAW_archive"], required_GPU_binary_sha256=support["required_GPU_binary_sha256"],
                    source_geometry_manifest_sha256=sha(geometry),
                    scope="Neutral frozen slab feasibility and rigid separation. Thickness, vacuum and reciprocal convergence pending.",
                    files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(manifest, indent=2) + "\n").encode()
    DEST.mkdir()
    for name, data in files.items():
        target = DEST / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
