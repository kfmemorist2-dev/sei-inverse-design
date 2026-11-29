"""Reconstruct exhausted Ag2S relaxation trajectories from closed GPU archives."""

import hashlib
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from vasp_runtime_precision_contract import require_actual_ediff

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/Ag2S_polymorph_relax_raw_20261121"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def max_component(vector):
    return float(np.abs(vector).max())


def matrix(step, field):
    return np.array([np.fromstring(row.text, sep=" ") for row in step.findall(f"varray[@name='{field}']/v")])


def sample(raw, leaf, saved, state, cfg, signature, previous, original_species):
    xml = raw.read(leaf + "vasprun.xml")
    structure_bytes = raw.read(leaf + "CONTCAR")
    seed = raw.read(leaf + "POSCAR")
    if seed != previous:
        raise ValueError(f"Broken geometry continuation: {leaf}")
    if (sha(xml), sha(structure_bytes)) != (saved["XML_sha256"], saved["CONTCAR_sha256"]):
        raise ValueError(f"Wrong raw point identity: {leaf}")
    outcar = raw.read(leaf + "OUTCAR")
    require_normal_gpu_termination(outcar, raw.read(leaf + "vasp.stdout"))
    require_same_paw(xml, signature)
    backend = json.loads(raw.read(leaf + "GPU_backend.json"))
    assert backend["Slurm_job_id"] == state["Slurm_job"] and backend["CUDA_VISIBLE_DEVICES"]
    assert not backend["CPU_fallback_allowed"] and backend["binary_sha256"] == cfg["required_GPU_binary_sha256"]
    tree = ET.fromstring(xml)
    runtime = {node.attrib["name"]: node.text.strip() for node in tree.findall("parameters//i") if node.text}
    expected = dict(IBRION=2, NSW=2, ISIF=3, ISYM=2, POTIM=.1, EDIFFG=0,
                    NELECT=state["source"]["NELECT"], ENMAX=state["cutoff_eV"])
    assert all(float(runtime[key]) == value for key, value in expected.items())
    assert list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split())) == state["kmesh"]
    incar = Incar.from_str(raw.read(leaf + "INCAR").decode())
    require_actual_ediff(outcar, incar["EDIFF"], runtime["EDIFF"])
    steps = tree.findall("calculation")
    assert len(steps) == saved["ionic_steps"] == 2
    assert all(0 < len(row.findall("scstep")) < int(runtime["NELM"]) for row in steps)
    last = steps[-1]
    force = float(np.linalg.norm(matrix(last, "forces"), axis=1).max())
    stress = matrix(last, "stress") * .1
    energy = float(last.findtext("energy/i[@name='e_0_energy']"))
    assert np.isclose(force, saved["max_force_eV_A"], atol=1e-12, rtol=0)
    assert np.allclose(stress, saved["stress_GPa"], atol=1e-12, rtol=0) and energy == saved["energy_eV"]
    geometry = Structure.from_str(structure_bytes.decode(), fmt="poscar")
    assert [site.specie.symbol for site in geometry] == original_species
    final_xml = tree.find("structure[@name='finalpos']")
    assert np.allclose(matrix(final_xml.find("crystal"), "basis"), geometry.lattice.matrix, atol=1e-6, rtol=0)
    cart_offset = matrix(final_xml, "positions") - geometry.frac_coords
    assert np.max(np.abs(cart_offset - np.rint(cart_offset))) < 1e-6
    return dict(
        label=saved["label"], XML_sha256=sha(xml), CONTCAR_sha256=sha(structure_bytes),
        maximum_force_eV_A=force, maximum_stress_component_GPa=max_component(stress),
        volume_A3=geometry.volume, energy_eV=energy, ionic_steps=len(steps),
        passed_force_and_stress=bool(force <= cfg["force_gate_eV_A"] and
                                     max_component(stress) <= cfg["residual_stress_gate_GPa"]),
        normal_gpu_termination=True, VASP_accuracy_stop_reported=b"reached required accuracy" in outcar,
    ), structure_bytes, geometry


def audit(folder):
    claim = json.loads((folder / "status.json").read_bytes())
    state = claim["scientific_worker_status"]
    package = claim["task"]["package"]
    job = claim["worker_job"]
    path = folder / "public_raw.zip"
    assert path.stat().st_size == claim["raw_archive"]["bytes"]
    digest = sha(path.read_bytes())
    assert digest == claim["raw_archive"]["sha256"]
    assert claim["stage"] == "driver_finished" and claim["exit_code"] == 0
    assert job == state["Slurm_job"] and state["stage"] == "parent_requires_further_relaxation"
    assert not state["DFT_property_admitted"] and not state["CPU_scientific_fallback"]
    prefix = f"campaigns/{package}/{folder.name}/job_{job}/"
    base = f"deployment/{package}/"
    results = []
    with zipfile.ZipFile(path) as raw:
        names = raw.namelist()
        assert len(names) == len(set(names)) and all(
            not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts and
            PurePosixPath(n).name not in {"POTCAR", "WAVECAR", "CHGCAR", "CHG", "WAVEDER"} for n in names
        )
        manifest = raw.read(base + "manifest.json")
        assert sha(manifest) == state["package_manifest_sha256"] == claim["task"]["manifest_sha256"]
        cfg = json.loads(manifest)
        assert json.loads(raw.read(prefix + "frozen_manifest.json")) == cfg
        assert json.loads(raw.read(prefix + "status.json")) == state
        driver = raw.read(prefix + "executed_driver.py")
        assert sha(driver) == cfg["files"][claim["task"]["driver"]]
        entry = state["source"]
        assert entry == cfg["materials"][claim["task"]["index"]]
        metadata = json.loads(raw.read(prefix + "paw_metadata.json"))
        restart = entry["restart_POSCAR"]
        start = raw.read(base + restart)
        previous_source = entry.get("chunk160_continue_source", entry["node_fail_source"])
        assert sha(start) == cfg["files"][restart] == previous_source["seed_sha256"]
        geometry = Structure.from_str(start.decode(), fmt="poscar")
        species = [site.specie.symbol for site in geometry]
        signature = [
            dict(atomspertype=species.count(element), element=element, valence=paw["ZVAL"], pseudopotential=paw["TITEL"])
            for element, paw in zip(entry["species_order"], metadata, strict=True)
        ]
        rows = json.loads(raw.read(prefix + "partial_result.json"))["points"]
        relaxation = [point for point in rows if point["label"].startswith("relax_chunk_")]
        assert [r["label"] for r in relaxation] == [f"relax_chunk_{i:03d}" for i in range(1, 161)]
        assert state["parent"] == relaxation[-1]
        previous = start
        for row in relaxation:
            proof, previous, geometry = sample(raw, prefix + row["label"] + "/", row, state, cfg,
                                               signature, previous, species)
            results.append(proof)
    assert not any(row["passed_force_and_stress"] for row in results) and not state["consecutive_parent_gates"]
    force = np.array([row["maximum_force_eV_A"] for row in results])
    return dict(
        job=job, node=claim["node"], terminal_worker_stage=state["stage"], archive_sha256=digest,
        parent_gate_eV_A=cfg["force_gate_eV_A"], parent_gate_GPa=cfg["residual_stress_gate_GPa"],
        candidate_checkpoint_label=results[-1]["label"], candidate_geometry_admitted=False,
        final_space_groups={str(tol): SpacegroupAnalyzer(geometry, symprec=tol).get_space_group_number()
                            for tol in (0.001, 0.01, 0.05)},
        last_20_force_min_eV_A=float(force[-20:].min()), last_20_force_max_eV_A=float(force[-20:].max()),
        last_20_force_end_minus_start_eV_A=float(force[-1] - force[-20]),
        last_20_energy_end_minus_start_eV_atom=(results[-1]["energy_eV"] - results[-20]["energy_eV"]) / len(species),
        points=results,
    )


def main():
    if not __debug__:
        raise RuntimeError("Raw audit requires Python assertions enabled")
    reports = {folder.name: audit(folder) for folder in sorted(SOURCE.glob("Ag2S_COD_*"))}
    assert set(reports) == {"Ag2S_COD_1509708", "Ag2S_COD_1509710", "Ag2S_COD_1544685"}
    result = dict(
        diagnosis="All 480 inspected relaxation chunks exhausted NSW=2 with preserved geometry continuity and closed SCF. "
                  "The final force and stress of all three candidates exceed parent-admission gates. "
                  "A longer uninterrupted relaxation with matched Hamiltonian is a test of the optimizer-restart effect.",
        reports=reports, new_parent_accepted=False, new_elastic_tensor_accepted=False,
    )
    (SOURCE / "raw_relaxation_audit.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for name, report in reports.items():
        print(name, report["points"][-1]["maximum_force_eV_A"],
              report["points"][-1]["maximum_stress_component_GPa"], report["last_20_force_end_minus_start_eV_A"])


if __name__ == "__main__":
    main()
