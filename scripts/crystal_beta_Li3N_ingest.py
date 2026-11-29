"""Attach the audited ideal beta-Li3N tensor to its actual undisplaced parent."""
import json
import zipfile
from pathlib import Path

from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_beta_nitride_native_GPU import replay
from crystal_property_ingest import sha, store_elastic
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_same_paw


PHASE = "project_polymorph:beta_Li3N_ideal"
CALCULATION = "DFT:L2:beta_Li3N_ideal:native:job194841"
PREFIX = "campaigns/polymorph_relax_continuation_v1/beta_Li3N_ideal/job_194841/"


def ingest_beta_nitride(connection, root):
    registry = json.loads((root / "config/job_registry.json").read_bytes())
    audit_file = registry.get("beta_Li3N_GPU_native_raw_audit")
    if not audit_file:
        return []
    audit_path = root / audit_file
    retained = json.loads(audit_path.read_bytes())
    audit, tensor = replay()
    if json.loads(json.dumps(audit)) != retained or not audit["raw_native_tensor_audit_passed"]:
        raise ValueError("Beta raw replay differs from the audited result")
    phase = connection.execute("SELECT formula,spacegroup_number,status FROM single_phase WHERE id=?", (PHASE,)).fetchone()
    if phase != ("Li3N", 194, "ordered_level0_only"):
        raise ValueError("Ideal beta catalog record differs")
    archive = audit["source_archive"]
    archive_path = root / "results/server_bundles" / archive["file"]
    parent = PREFIX + "relax2/CONTCAR"
    with zipfile.ZipFile(archive_path) as raw:
        payload = raw.read(parent)
        structure = Structure.from_str(payload.decode(), fmt="poscar")
        seed = Structure.from_file(root / "results/crystal_database_v1/standardized/project_polymorph_beta_Li3N_ideal.cif")
        if (not structure.is_ordered or structure.composition.get_el_amt_dict() != {"Li": 6, "N": 2}
            or SpacegroupAnalyzer(structure, symprec=.01).get_space_group_number() != 194
            or not StructureMatcher(scale=False).fit(seed, structure)):
            raise ValueError("Relaxed beta crystal does not match the ideal catalog model")
        if any(raw.read(PREFIX + stage + "/POSCAR") != payload for stage in ("elastic0", "elastic1")):
            raise ValueError("Native tensor is bound to another parent")
        parent_xml = raw.read(PREFIX + "relax2/vasprun.xml")
        signature = paw_signature(parent_xml)
        raw_checks = []
        for stage in ("elastic0", "elastic1"):
            xml = raw.read(PREFIX + stage + "/vasprun.xml")
            require_same_paw(xml, signature)
            raw_checks.append(dict(stage=stage, XML_sha256=sha(xml),
                                   OUTCAR_sha256=sha(raw.read(PREFIX + stage + "/OUTCAR"))))
        method = dict(INCAR=dict(Incar.from_str(raw.read(PREFIX + "elastic1/INCAR").decode())),
                      kmesh=unshifted_gamma_mesh(raw.read(PREFIX + "elastic1/KPOINTS").decode()),
                      actual_XML_PAW_signature=signature, coordinate_frame="actual VASP Cartesian axes",
                      Voigt_order=["xx", "yy", "zz", "yz", "xz", "xy"])
    scope = dict(phase="beta_Li3N_ideal", crystal_formula="Li3N", polymorph="P63/mmc",
                 atoms=8, charge_e=0, NELECT=28, ideal_full_occupancy=True,
                 gamma_soft_mode_flag=audit["gamma_soft_mode_flag"],
                 full_phonon_stability_verified=False, fracture_toughness_assigned=False,
                 absolute_conductivity_assigned=False, partially_occupied_experimental_phase=False)
    controls = dict(tensor_comparison=audit["tensor_comparison"], parent_force_eV_A=audit["parent_force_eV_A"],
                    parent_stress_component_GPa=audit["parent_stress_component_GPa"],
                    all_displacement_SCF_checks_passed=True, full_phonon_stability_verified=False)
    provenance = dict(source_archive=archive, parent_member=parent, parent_raw_sha256=sha(payload),
                      parent_XML_sha256=sha(parent_xml), displacement_raw_checks=raw_checks,
                      analyzer_sha256=sha((root / "scripts/audit_beta_nitride_native_GPU.py").read_bytes()),
                      importer_sha256=sha(Path(__file__).read_bytes()))
    return [store_elastic(connection, CALCULATION, PHASE, method, scope, audit_file,
                          sha(audit_path.read_bytes()), provenance, payload, structure, tensor,
                          audit["properties"], controls)]
