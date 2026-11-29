"""Materialize the original Ag reference and its checked V100 half-step tensor."""
import io
import json
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_Ag_native_halfstep_20261115 import replay
from audit_closed_level1_GPU_case_v1 import same_geometry
from crystal_property_ingest import sha, store_elastic
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result


PHASE_ID = "COD:9008459"
CALCULATION = "DFT:L2:Ag:reference_native:cpu194740_v100_controller2956679"
PREFIX = "campaigns/bulk_pilot_v1/Ag/"


def raw_stage(archive, label, folder, signature):
    name = PREFIX + label + "/"
    xml = archive.read(name + "vasprun.xml")
    (folder / "vasprun.xml").write_bytes(xml)
    require_same_paw(xml, signature)
    if b"General timing and accounting" not in archive.read(name + "OUTCAR"):
        raise ValueError("Ag source stage did not terminate normally")
    q = charge_and_result(folder)
    if q["NELECT"] != 11 or q["charge_e"] != 0 or q["forces_eV_A"].shape != (1, 3):
        raise ValueError("Expected neutral primitive silver")
    return dict(energy_eV=q["energy_eV"], stress_GPa=(q["stress_VASP_kbar"]*.1).tolist(),
                max_force_eV_A=float(np.linalg.norm(q["forces_eV_A"], axis=1).max()),
                XML_sha256=sha(xml),
                ENCUT_eV=Incar.from_str(archive.read(name + "INCAR").decode())["ENCUT"],
                kmesh=unshifted_gamma_mesh(archive.read(name + "KPOINTS").decode()))


def ingest_ag_reference(connection, root):
    from sei import vrh

    relative = "results/Ag_native_terminal_raw_20261115/halfstep_source_bound_audit.json"
    audit_path = root / relative
    if not audit_path.is_file():
        return []
    phase = connection.execute("SELECT formula,spacegroup_number,status FROM single_phase WHERE id=?",(PHASE_ID,)).fetchone()
    if phase != ("Ag", 225, "ordered_level0_only"):
        raise ValueError("Ag reference catalog identity differs")
    payload_audit = audit_path.read_bytes()
    audit = replay()
    if audit != json.loads(payload_audit) or not audit["native_halfstep_raw_comparison_passed"]:
        raise ValueError("Retained Ag half-step result differs from replay")
    config = json.loads((root/"deployment/Ag_native_GPU_halfstep_QA_v1/manifest.json").read_bytes())
    record = config["records"][0]
    source = record["source_CPU_archive"]
    archive_path = root/"results/server_bundles"/source["file"]
    if archive_path.stat().st_size != source["bytes"] or sha(archive_path.read_bytes()) != source["sha256"]:
        raise ValueError("Actual Ag CPU source archive differs")
    gpu = audit_path.parent
    signature = paw_signature((gpu/"vasprun.xml").read_bytes())
    with zipfile.ZipFile(archive_path) as raw, tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        payload = raw.read(PREFIX+"relax/CONTCAR")
        source_state = json.loads(raw.read(PREFIX+"status.json"))
        report = json.loads(raw.read(PREFIX+"convergence.json"))
        if (source_state["job_id"] != "194740" or not source_state["convergence_passed"]
            or not report["accepted"] or report["chosen"] != "krefine3_850"):
            raise ValueError("Archived Ag CPU identity/convergence differs")
        if (payload != raw.read(PREFIX+"elastic/POSCAR") or sha(payload) != record["source_input_sha256"]["POSCAR"]
            or sha(raw.read(PREFIX+"elastic/OUTCAR")) != audit["reference_OUTCAR_sha256"]
            or sha(raw.read(PREFIX+"elastic/vasprun.xml")) != record["source_CPU_XML_sha256"]):
            raise ValueError("Reference CPU tensor and half-step GPU tensor do not share the same parent")
        stages = {label: raw_stage(raw, label, folder, signature)
                  for label in ("samefine750", "krefine2_850", "krefine3_850", "relax", "elastic")}
        relaxed = stages["relax"]
        geometry = read(io.StringIO(payload.decode()), format="vasp")
        (folder/"vasprun.xml").write_bytes(raw.read(PREFIX+"relax/vasprun.xml"))
        same_geometry(geometry, read(folder/"vasprun.xml", format="vasp-xml"))
        same_geometry(geometry, read(gpu/"POSCAR", format="vasp"))
        if relaxed["max_force_eV_A"] > .005 or np.max(np.abs(relaxed["stress_GPa"])) > .05:
            raise ValueError("Actual Ag parent missed the force/stress gate")
        chosen = stages["krefine3_850"]
        coarser = stages["krefine2_850"]
        lower = stages["samefine750"]
        scans = ("samefine750", "krefine2_850", "krefine3_850")
        if (lower["kmesh"] != chosen["kmesh"] or coarser["ENCUT_eV"] != chosen["ENCUT_eV"]
            or lower["ENCUT_eV"] != 750 or chosen["ENCUT_eV"] != 850
            or chosen["kmesh"] != [39]*3 or coarser["kmesh"] != [30]*3
            or len({raw.read(PREFIX+label+"/POSCAR") for label in scans}) != 1):
            raise ValueError("Ag numerical controls do not isolate cutoff and k-point changes")
        differences = {}
        for kind, alternative in (("cutoff", lower), ("kpoint", coarser)):
            delta = dict(energy_eV_atom=abs(chosen["energy_eV"]-alternative["energy_eV"]),
                         stress_GPa=float(np.max(np.abs(np.array(chosen["stress_GPa"])-alternative["stress_GPa"]))))
            if delta != report[kind+"_difference"] or delta["energy_eV_atom"] > .001 or delta["stress_GPa"] > .05:
                raise ValueError(f"Ag {kind} control failed")
            differences[kind] = delta
    structure = Structure.from_str(payload.decode(), fmt="poscar")
    if SpacegroupAnalyzer(structure, symprec=.01).get_space_group_number() != 225:
        raise ValueError("Relaxed Ag reference is not FCC")
    tensor = np.array(audit["actual_Cij_GPa"])
    controls = dict(tensor_comparison=audit["comparison"], initial_geometry_controls=differences,
                    actual_parent_force_eV_A=relaxed["max_force_eV_A"],
                    actual_parent_stress_component_GPa=float(np.max(np.abs(relaxed["stress_GPa"]))),
                    full_tensor_cutoff_and_kpoint_sensitivity_verified=False, full_phonon_stability_verified=False)
    method = dict(INCAR=dict(Incar.from_file(gpu/"INCAR")), kmesh=unshifted_gamma_mesh((gpu/"KPOINTS").read_text()),
                  reference_cpu_job=194740, actual_GPU_controller_pid=2956679,
                  actual_XML_PAW_signature=signature, Voigt_order=["xx","yy","zz","yz","xz","xy"])
    scope = dict(phase="Ag", atoms=1, charge_e=0, NELECT=11, metal_reference=True,
                 full_phonon_stability_verified=False, fracture_toughness_assigned=False,
                 electronic_insulation_verified=False, absolute_conductivity_assigned=False)
    provenance = dict(source_archive=source, parent_member=PREFIX+"relax/CONTCAR",
                      original_CPU_stages=stages, gpu_halfstep_OUTCAR_sha256=audit["actual_OUTCAR_sha256"],
                      gpu_halfstep_XML_sha256=sha((gpu/"vasprun.xml").read_bytes()),
                      analyzer_sha256=sha((root/"scripts/audit_Ag_native_halfstep_20261115.py").read_bytes()),
                      importer_sha256=sha(Path(__file__).read_bytes()))
    return [store_elastic(connection, CALCULATION, PHASE_ID, method, scope, relative,
                          sha(payload_audit), provenance, payload, structure, tensor, vrh(tensor), controls)]
