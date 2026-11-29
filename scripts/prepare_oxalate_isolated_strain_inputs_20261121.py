"""Freeze isolated strain inputs at the actual closed native oxalate geometries."""

import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from ase.io import read, write

from audit_oxalate_native_exit137_20261121 import CASE, ROOT, array, audit


TARGET = ROOT / "deployment/Li2C2O4_exact_strain_replay_v1"


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def build():
    evidence = audit()
    job = evidence["worker_job_identifier"]
    with ZipFile(CASE / "public_raw.zip") as raw:
        base, = [name.removesuffix("vasprun.xml") for name in raw.namelist()
                 if name.endswith(f"/job_{job}/base015/vasprun.xml")]
        raw_xml = raw.read(base + "vasprun.xml")
        raw_incar = raw.read(base + "INCAR")
        raw_kpoints = raw.read(base + "KPOINTS")
        parent_bytes = raw.read(base + "POSCAR")
        audit_name = base.removesuffix("base015/") + "source_raw_audit.json"
        source = json.loads(raw.read(audit_name))
        frozen = json.loads(raw.read(base.removesuffix("base015/") + "frozen_manifest.json"))
    if digest(parent_bytes) != source["actual_relaxed_parent_CONTCAR_sha256"]:
        raise ValueError("Native seed differs from the audited parent")
    records = [ET.fromstring(block) for block in re.findall(rb"<calculation>.*?</calculation>", raw_xml, re.S)]
    template = read(io.StringIO(parent_bytes.decode()), format="vasp")
    ref_positions = array(records[0], "structure/varray[@name='positions']", (16, 3))
    native_parent = array(records[0], "structure/crystal/varray[@name='basis']", (3, 3))
    if not np.allclose(native_parent, template.cell.array, atol=1e-7, rtol=0):
        raise ValueError("Native parent cell differs from the starting cell")
    delta = ref_positions - template.get_scaled_positions(wrap=False)
    if np.max(np.abs(delta - np.rint(delta))) > 1e-7:
        raise ValueError("Native parent positions differ from the starting positions")
    native_tags = dict(line.split("=", 1) for line in raw_incar.decode().splitlines() if "=" in line)
    native_tags = {key.strip(): value.strip() for key, value in native_tags.items()}
    point_tags = dict(native_tags, IBRION="-1", NSW="0", ISIF="2")
    # IBRION=-1 selects an independent static calculation, so the native
    # ionic displacement and stencil settings are inapplicable.
    for key in ("POTIM", "NFREE", "EDIFFG"):
        point_tags.pop(key)

    files = {
        "parent_POSCAR": parent_bytes,
        "INCAR": "".join(f"{k} = {v}\n" for k, v in point_tags.items()).encode("ascii"),
        "KPOINTS": raw_kpoints,
    }
    points = []
    for pair in evidence["pairs"]:
        if pair["kind"] != "clamped_fractional_cell_strain":
            continue
        for sign, block in zip((1, -1), pair["xml_blocks_one_based"], strict=True):
            record = records[block - 1]
            lattice = array(record, "structure/crystal/varray[@name='basis']", (3, 3))
            positions = array(record, "structure/varray[@name='positions']", (16, 3))
            atoms = template.copy()
            atoms.set_cell(lattice)
            atoms.set_scaled_positions(positions)
            poscar = io.StringIO()
            write(poscar, atoms, format="vasp", direct=True, sort=False, vasp5=True)
            reread = read(io.StringIO(poscar.getvalue()), format="vasp")
            if (reread.get_chemical_symbols() != template.get_chemical_symbols()
                    or not np.allclose(reread.cell.array, lattice, atol=1e-10, rtol=0)
                    or not np.allclose(reread.get_scaled_positions(wrap=False), positions, atol=1e-10, rtol=0)):
                raise ValueError("POSCAR round trip changed geometry or atom ordering")
            name = f"strain_{block:02d}_POSCAR"
            files[name] = poscar.getvalue().encode("ascii")
            points.append({
                "source_xml_block_one_based": block,
                "POSCAR": name,
                "engineering_strain": [sign * x for x in pair["engineering_strain"]],
                "native_Cauchy_stress_GPa": (-0.1 * array(record, "varray[@name='stress']", (3, 3))).tolist(),
                "native_force_eV_A": array(record, "varray[@name='forces']", (16, 3)).tolist(),
                "native_free_energy_eV": float(record.find("energy/i[@name='e_fr_energy']").text),
            })
    if len(points) != 12:
        raise ValueError("Expected twelve opposite-sign strain geometries")
    manifest = {
        "case": TARGET.name,
        "source_worker": job,
        "source_archive_sha256": evidence["archive_sha256"],
        "source_XML_sha256": digest(raw_xml),
        "required_GPU_binary_sha256": frozen["required_GPU_binary_sha256"],
        "PAW_archive": frozen["PAW_archive"],
        "PAW_metadata": source["source_case"]["PAW_metadata"],
        "expected_PAW_signature": source["actual_PAW_signature"],
        "fixed_electronic_INCAR_tags": point_tags,
        "changed_native_INCAR_tags": ["IBRION", "NSW", "ISIF", "POTIM", "NFREE", "EDIFFG"],
        "points": points,
        "first_parity_pair_XML_blocks": [2, 3],
        "process_per_static_strain": True,
        "task_scope": "Clamped static parity before isolated fixed-cell ion relaxation",
        "scientific_admission": False,
        "files": {name: digest(payload) for name, payload in files.items()},
    }
    files["manifest.json"] = (json.dumps(manifest, indent=2, allow_nan=False) + "\n").encode()
    if TARGET.exists():
        if set(files) != {path.name for path in TARGET.iterdir()} or any(
                (TARGET / name).read_bytes() != payload for name, payload in files.items()):
            raise ValueError("Existing package differs from the reconstructed frozen inputs")
    else:
        TARGET.mkdir()
        for name, payload in files.items():
            (TARGET / name).write_bytes(payload)
    print(json.dumps({"isolated_strains": len(points), "manifest_sha256": digest(files["manifest.json"])}))


if __name__ == "__main__":
    build()
