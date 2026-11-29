"""Compare VASP's native strain records with the two standalone oxalate replays."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

from audit_oxalate_native_exit137_20261121 import CASE, ROOT, array
from neb_raw_identity_contract import require_same_paw


FFT_AND_ELECTRONIC_KEYS = (
    "NGX", "NGY", "NGZ", "NGXF", "NGYF", "NGZF", "ISYM", "ENMAX",
    "ENAUG", "NBANDS", "NELECT", "ISPIN", "ISMEAR", "SIGMA", "IALGO", "PREC",
    "LREAL", "GGA", "ISTART", "ICHARG",
)


def open_verified(path, receipt):
    if path.stat().st_size != receipt["bytes"]:
        raise ValueError(f"Archive byte count mismatch for {path}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != receipt["sha256"]:
        raise ValueError(f"Archive digest mismatch for {path}")
    return ZipFile(path)


def read_native(raw, suffix):
    name, = (name for name in raw.namelist() if name.endswith("/base015/" + suffix))
    return raw.read(name)


def parameter_values(header, outcar):
    values = {key: header.findtext(f"parameters//i[@name='{key}']").strip()
              for key in FFT_AND_ELECTRONIC_KEYS}
    ediff, = re.findall(rb"\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM", outcar)
    values["EDIFF"] = float(ediff)
    return values


def basis_counts(outcar):
    rows = re.findall(rb"(?m)^\s*k-point\s+(\d+)\s*:\s*[^\r\n]*plane waves:\s*(\d+)", outcar)
    return [int(count) for _, count in rows]


def energy(record):
    return float(record.findtext("energy/i[@name='e_fr_energy']"))


def audit(replay_case):
    native_receipt = json.loads((CASE / "status.json").read_bytes())["raw_archive"]
    replay_receipt = json.loads((replay_case / "archive_receipt.json").read_bytes())
    with open_verified(CASE / "public_raw.zip", native_receipt) as native:
        xml = read_native(native, "vasprun.xml")
        header = ET.fromstring(xml.split(b"<calculation>", 1)[0] + b"</modeling>")
        records = [ET.fromstring(record) for record in re.findall(rb"<calculation>.*?</calculation>", xml, re.S)]
        native_outcar = read_native(native, "OUTCAR")
        native_backend = json.loads(read_native(native, "GPU_backend.json"))
    parent_counts = basis_counts(native_outcar.split(b"Finite differences:", 1)[0])
    displaced_counts_reported = basis_counts(native_outcar.split(b"Finite differences:", 1)[1])
    native_first_symmetry = [int(n) for n in re.findall(
        rb"INISYM returns: Found\s+(\d+) space group operations", native_outcar
    )][:3]
    native_first_k_counts = [int(n) for n in re.findall(
        rb"Found\s+(\d+) irreducible k-points:", native_outcar
    )][:3]
    rows = []
    stress = []
    with open_verified(replay_case / "public_raw.zip", replay_receipt) as replay:
        manifest = json.loads(replay.read("manifest.json"))
        paw = require_same_paw(ET.tostring(header), manifest["expected_PAW_signature"])
        for block in (2, 3):
            prefix = f"block_{block:02d}/"
            static_xml = replay.read(prefix + "vasprun.xml")
            require_same_paw(static_xml, paw)
            static = ET.fromstring(static_xml)
            record, = static.findall("calculation")
            original = records[block - 1]
            outcar = replay.read(prefix + "OUTCAR")
            counts = basis_counts(outcar)
            backend = json.loads(replay.read(prefix + "GPU_backend.json"))
            for xpath, shape in (("structure/crystal/varray[@name='basis']", (3, 3)),
                                 ("structure/varray[@name='positions']", (16, 3))):
                if not np.allclose(array(original, xpath, shape), array(record, xpath, shape), atol=1e-7, rtol=0):
                    raise ValueError(f"Geometry mismatch for block {block}: {xpath}")
            for tag, shape in (("kpointlist", (155, 3)), ("weights", (155, 1))):
                xpath = f"kpoints/varray[@name='{tag}']"
                if not np.array_equal(array(header, xpath, shape), array(static, xpath, shape)):
                    raise ValueError(f"Reported k-point data differs for block {block}: {tag}")
            if parameter_values(header, native_outcar) != parameter_values(static, outcar):
                raise ValueError(f"Electronic settings or FFT grid differs for block {block}")
            if backend["binary_sha256"] != native_backend["binary_sha256"]:
                raise ValueError(f"GPU binary differs for block {block}")
            ops, = re.findall(rb"INISYM returns: Found\s+(\d+) space group operations", outcar)
            if (int(ops) != native_first_symmetry[block - 1] or len(counts) != native_first_k_counts[block - 1]
                    or len(counts) != len(parent_counts)):
                raise ValueError(f"Symmetry or k-point count mismatch for block {block}")
            base_stress = -0.1 * array(original, "varray[@name='stress']", (3, 3))
            static_stress = -0.1 * array(record, "varray[@name='stress']", (3, 3))
            stress.append((base_stress, static_stress))
            rows.append({
                "native_XML_block": block,
                "symmetry_operations_both": int(ops),
                "irreducible_kpoints_both": len(counts),
                "standalone_Gamma_plane_waves": counts[0],
                "standalone_minus_native_parent_plane_wave_count_min_max": [
                    min(a - b for a, b in zip(counts, parent_counts, strict=True)),
                    max(a - b for a, b in zip(counts, parent_counts, strict=True)),
                ],
                "standalone_minus_native_free_energy_eV_atom": (energy(record) - energy(original)) / 16,
                "max_stress_difference_GPa": float(np.max(np.abs(static_stress - base_stress))),
            })
    strain = [p["engineering_strain"][0] for p in manifest["points"]
              if p["source_xml_block_one_based"] in (2, 3)]
    if len(strain) != 2 or not strain[0] > 0 > strain[1]:
        raise ValueError("Expected signed axial strain pair")
    slopes = (np.array(stress[0]) - np.array(stress[1])) / (strain[0] - strain[1])
    return {
        "native_archive_sha256": native_receipt["sha256"],
        "standalone_archive_sha256": replay_receipt["sha256"],
        "matched_electronic_settings": parameter_values(header, native_outcar),
        "matched_PAW_signature": paw,
        "matched_GPU_binary_sha256": native_backend["binary_sha256"],
        "native_parent_Gamma_plane_waves": parent_counts[0],
        "native_displaced_per_k_plane_wave_count_rows_logged": len(displaced_counts_reported),
        "standalone_pairs": rows,
        "native_central_xx_Cauchy_stress_slope_GPa": float(slopes[0, 0, 0]),
        "standalone_central_xx_Cauchy_stress_slope_GPa": float(slopes[1, 0, 0]),
        "max_central_Cauchy_stress_slope_difference_GPa": float(np.max(np.abs(slopes[1] - slopes[0]))),
        "leading_hypothesis": "Native finite differences may retain the parent basis; standalone runs initialize a new basis at each strained cell.",
        "native_strained_basis_verified": False,
        "elastic_tensor_admitted": False,
        "method_reference": "https://vasp.at/wiki/Pulay_stress",
    }


if __name__ == "__main__":
    case = ROOT / "results/oxalate_200042_terminal"
    result = audit(case)
    serialized = json.dumps(result, indent=2, allow_nan=False) + "\n"
    (case / "native_static_diagnosis.json").write_text(serialized, encoding="utf-8")
    print(serialized)
