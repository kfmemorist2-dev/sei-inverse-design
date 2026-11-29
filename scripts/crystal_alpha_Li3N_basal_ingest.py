"""Bind the audited alpha-Li3N basal snapshot-chain observations to actual geometries."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor

from audit_closed_level1_GPU_case_v1 import same_geometry
from crystal_property_ingest import encode, sha
from verify_Li3N_chain_with_refined_endpoints import replay

CHAIN = "results/Li3N_refined_endpoint_chain_v1/analysis.json"
CONTROL = "results/frozen_barrier_raw_audits/20261106T000859Z/Li3N_refined_chain_frozen_checks_v2/analysis.json"
CHECKPOINT = "results/dedicated_checkpoints/20261106T000847Z"
PACKAGE = "deployment/Li3N_refined_chain_frozen_checks_v2"


def ingest_alpha_Li3N_basal(connection, root):
    chain, images = replay(root)
    if chain != json.loads((root / CHAIN).read_bytes()) or not chain["full_chain_force_0p005_gate_accepted"]:
        raise ValueError("Refined chain did not reproduce the archived acceptance")
    controls = json.loads((root / CONTROL).read_bytes())
    checkpoint = root / CHECKPOINT
    inventory = json.loads((checkpoint / "manifest.json").read_bytes())["checkpoints"]
    receipt = next(r for r in inventory if r["sha256"] == controls["source_checkpoint_sha256"])
    archive = checkpoint / receipt["local_file"]
    if archive.stat().st_size != receipt["bytes"] or receipt["licensed_PAW_or_binaries_included"]:
        raise ValueError("Unexpected frozen-control archive")
    with tempfile.TemporaryDirectory(dir=root / "results") as tmp:
        output = Path(tmp) / "reaudit"
        subprocess.run([sys.executable, str(root / "scripts/audit_frozen_barrier_outputs.py"),
                        "--archive", str(archive), "--expected-sha256", receipt["sha256"],
                        "--output-directory", str(output)], check=True, stdout=subprocess.PIPE)
        replayed = json.loads((output / "analysis.json").read_bytes())
    if (replayed.pop("source_archive_queue_prefix") != f"queue/{receipt['job']}/"
        or replayed != controls or not controls["all_expected_calls_closed"]
        or not controls["frozen_geometry_energy_sensitivity_accepted"]
        or controls["actual_PAW_sha256"] != chain["PAW_sha256"]):
        raise ValueError("Archived static numerical controls differ")
    package = root / PACKAGE
    config = json.loads((package / "manifest.json").read_bytes())
    if config["metadata"]["source_trajectory_sha256"] != chain["verified_chain_sha256"]:
        raise ValueError("Frozen controls refer to another path")
    saddle = max(range(len(images)), key=lambda i: chain["energies_eV"][i])
    if not 0 < saddle < len(images) - 1:
        raise ValueError("No interior energy maximum")
    for record in config["records"]:
        expected_index = 0 if record["geometry"] == "initial" else saddle
        if record["image_index"] != expected_index:
            raise ValueError("Frozen control refers to another image")
        poscar = package / record["folder"] / "POSCAR"
        if sha(poscar.read_bytes()) != config["files"][record["folder"] + "/POSCAR"]:
            raise ValueError("Retained frozen geometry changed")
        same_geometry(read(poscar, format="vasp"), images[expected_index])
    scope = dict(phase="alpha_Li3N", charge_e=-1, NELECT=110, atoms=31, supercell=[2,2,2],
                 optimizer_rerun_with_refined_endpoints=False, endpoint_Hessians_verified=False,
                 neutral_parent_Gamma_soft_mode_unresolved=True, complete_network_verified=False,
                 finite_size_converged=False, ionic_conductivity_assigned=False,
                 multiobjective_ranking_admitted=False)
    method = dict(actual_quantum_signature=chain["actual_quantum_signature"], path="basal",
                  projected_forces_recomputed_with_refined_endpoints=True, new_DFT_performed=False)
    evidence = dict(chain_audit=CHAIN, chain_audit_sha256=sha((root / CHAIN).read_bytes()), frozen_control_audit=CONTROL,
                    frozen_control_audit_sha256=sha((root / CONTROL).read_bytes()), frozen_checkpoint=receipt,
                    chain=chain, frozen_controls=controls, scope=scope)
    report = root / "results/crystal_database_v1/alpha_Li3N_basal_chain_raw_audit.json"
    report.write_text(encode(evidence) + "\n", encoding="utf-8")
    relative = report.relative_to(root).as_posix()
    calc = "DFT_DERIVED:Li3N:basal:refined_endpoint_snapshot_chain"
    connection.execute("INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)",
                       (calc, "COD:1544904", "charged_vacancy_refined_endpoint_snapshot_chain",
                        encode(method), encode(scope), relative, sha(report.read_bytes()),
                        encode(dict(chain_audit=CHAIN, frozen_control_audit=CONTROL))))
    hashes = [chain["endpoints"][0]["XML_sha256"], *(r["XML_sha256"] for r in chain["interior_snapshots"]),
              chain["endpoints"][1]["XML_sha256"]]
    for i, (atoms, digest) in enumerate(zip(images, hashes)):
        role = "refined_initial" if i == 0 else "refined_final" if i == len(images)-1 else "interior_snapshot"
        connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                           (f"{calc}:{i}", calc, role, digest, encode(AseAtomsAdaptor.get_structure(atoms).as_dict())))
    controls_scope = dict(force_eV_A=chain["full_chain_force_metric_eV_A"], frozen_controls=controls["checks"],
                          frozen_target_eV=controls["phase_specific_target_eV"])
    for key in ("forward_barrier_eV", "reverse_barrier_eV"):
        connection.execute("INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
                           (calc + ":" + key, calc, f"{calc}:{saddle}", key, encode(chain[key]), "eV",
                            "snapshot_chain_barrier_with_recomputed_CI_forces", encode(controls_scope), 0))
    return [dict(calculation_id=calc, phase="Li3N", observations=2, source_audit=relative)]
