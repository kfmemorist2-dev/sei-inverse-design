"""Compare the native VASP strain blocks with fixed- and variable-basis GPU replays."""

import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from audit_oxalate_native_static_difference import (
    CASE, ROOT, array, basis_counts, energy, open_verified, read_native,
)
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(folder):
    scheduler = (folder / "job200192_accounting.txt").read_text(encoding="utf-8-sig").strip()
    if not scheduler.startswith("200192|COMPLETED|0:0|"):
        raise ValueError("Slurm did not close job 200192 successfully")
    native_receipt = json.loads((CASE / "status.json").read_bytes())["raw_archive"]
    with open_verified(CASE / "public_raw.zip", native_receipt) as native:
        native_xml = read_native(native, "vasprun.xml")
        header = ET.fromstring(native_xml.split(b"<calculation>", 1)[0] + b"</modeling>")
        native_blocks = [ET.fromstring(x) for x in re.findall(rb"<calculation>.*?</calculation>", native_xml, re.S)]
        native_basis = basis_counts(read_native(native, "OUTCAR").split(b"Finite differences:", 1)[0])
        native_backend = json.loads(read_native(native, "GPU_backend.json"))
    receipt = json.loads((folder / "archive_receipt.json").read_bytes())
    package = ROOT / "deployment/Li2C2O4_basis_control_GPU_v1"
    with open_verified(folder / "public_raw.zip", receipt) as replay:
        manifest = replay.read("manifest.json")
        if manifest != (package / "manifest.json").read_bytes() or (
            "SEI_REPLAY_MANIFEST_SHA256=" + sha(manifest) not in (package / "run.sbatch").read_text()
        ):
            raise ValueError("Manifest does not match the submitted package")
        cfg = json.loads(manifest)
        driver = replay.read("executed_driver.py")
        if sha(driver) != cfg["files"]["run_oxalate_basis_control.py"]:
            raise ValueError("Executed driver changed")
        saved = json.loads(replay.read("status.json"))
        assert saved["stage"] == "closed_requires_independent_raw_audit"
        assert not saved["scientific_admission"] and len(saved["points"]) == 4
        parent_basis = basis_counts(replay.read("parent/OUTCAR"))
        if len(parent_basis) != 155 or parent_basis != native_basis:
            raise ValueError("Reconstructed parent basis differs from native calculation")
        require_same_paw(ET.tostring(header), cfg["expected_PAW_signature"])
        rows = []
        for block in (2, 3):
            for restart in (1, 2):
                prefix = f"block_{block:02d}_restart_{restart}/"
                source = native_blocks[block - 1]
                xml = replay.read(prefix + "vasprun.xml")
                tree = ET.fromstring(xml)
                record, = tree.findall("calculation")
                outcar = replay.read(prefix + "OUTCAR")
                require_normal_gpu_termination(outcar, replay.read(prefix + "vasp.stdout"))
                require_same_paw(xml, cfg["expected_PAW_signature"])
                backend = json.loads(replay.read(prefix + "GPU_backend.json"))
                assert backend["Slurm_job_id"] == "200192" and backend["CUDA_VISIBLE_DEVICES"]
                assert not backend["CPU_fallback_allowed"]
                assert backend["binary_sha256"] == native_backend["binary_sha256"] == cfg["required_GPU_binary_sha256"]
                assert int(tree.findtext("parameters//i[@name='ISTART']")) == restart
                assert float(tree.findtext("parameters//i[@name='NELECT']")) == float(header.findtext("parameters//i[@name='NELECT']"))
                for key in ("kpointlist", "weights"):
                    xpath = f"kpoints/varray[@name='{key}']"
                    shape = (155, 3 if key == "kpointlist" else 1)
                    assert np.array_equal(array(header, xpath, shape), array(tree, xpath, shape))
                for xpath, shape in (("structure/crystal/varray[@name='basis']", (3, 3)),
                                     ("structure/varray[@name='positions']", (16, 3))):
                    assert np.allclose(array(source, xpath, shape), array(record, xpath, shape), atol=1e-7, rtol=0)
                counts = basis_counts(outcar)
                assert len(counts) == len(parent_basis)
                assert (counts == parent_basis) if restart == 2 else counts[0] == cfg["cold_static_gamma_plane_waves"][str(block)]
                point, = [p for p in saved["points"] if (p["source_xml_block_one_based"], p["actual_ISTART"]) == (block, restart)]
                delta = {"energy_eV_atom": abs(energy(record) - energy(source)) / 16}
                for name, shape, unit, factor in (("forces", (16, 3), "force_eV_A", 1),
                                                    ("stress", (3, 3), "stress_GPa", .1)):
                    xpath = f"varray[@name='{name}']"
                    delta[unit] = float(np.abs(array(record, xpath, shape) - array(source, xpath, shape)).max() * factor)
                assert sha(xml) == point["raw_XML_sha256"] and counts == point["plane_wave_counts"]
                for key in delta:
                    assert np.isclose(delta[key], point["maximum_absolute_differences"][key], atol=1e-12, rtol=0)
                passed = all(value <= saved["criteria"][key] for key, value in delta.items())
                assert passed == point["clamped_static_parity_passed"] == (restart == 2)
                rows.append(dict(block=block, ISTART=restart, gamma_plane_waves=counts[0],
                                 errors=delta, parity_passed=passed, raw_XML_sha256=sha(xml)))
    return dict(scheduler=scheduler, native_source_sha256=native_receipt["sha256"],
                replay_archive_sha256=receipt["sha256"], manifest_sha256=sha(manifest),
                rows=rows, parent_gamma_plane_waves=parent_basis[0], elastic_tensor_admitted=False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the audit with assertions enabled")
    folder = Path(sys.argv[1])
    serialized = json.dumps(audit(folder), indent=2, allow_nan=False) + "\n"
    (folder / "oxalate_fixed_basis_raw_audit_200192.json").write_text(serialized, encoding="utf-8")
    print(serialized)
