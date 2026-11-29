"""Prepare a common-precision energy comparison of the ideal Li3N polymorphs."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from neb_raw_identity_contract import paw_signature


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "deployment/AgF_PBE_same_HSE_frames_GPU_v1"
NAME = "Li3N_polymorph_energy_GPU_v1"
DRIVER = "run_AgF_PBE_shear_controls_GPU_v1.py"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    template = json.loads((TEMPLATE / "manifest.json").read_bytes())
    paw_pool = json.loads((ROOT / "deployment/Li_metal_candidate_static_GPU_v1/manifest.json").read_bytes())
    pool = {item["species"]: item for row in paw_pool["materials"] for point in row["points"] for item in point["PAW"]}
    if paw_pool["PAW_archive"] != template["PAW_archive"]:
        raise ValueError("GPU PAW archive differs across the prior controls")
    files, configs = {}, []
    source_audits = (("alpha", "alpha_Li3N_strict_GPU_native_raw_audit_v1"),
                     ("beta", "beta_Li3N_native_GPU_raw_audit_v1"))
    for phase, folder in source_audits:
        audit_bytes = (ROOT / "results" / folder / "analysis.json").read_bytes()
        audit = json.loads(audit_bytes)
        source = audit["source_archive"]
        source_path = ROOT / "results/server_bundles" / source["file"]
        if not audit["raw_native_tensor_audit_passed"] or sha(source_path.read_bytes()) != source["sha256"]:
            raise ValueError("Parent archive provenance differs")
        with ZipFile(source_path) as z:
            xml_name, = (name for name in z.namelist() if name.endswith("/relax2/vasprun.xml"))
            xml = z.read(xml_name)
            raw = ET.fromstring(xml)
            last = raw.findall("calculation")[-1]
            cell = np.array([list(map(float, v.text.split())) for v in last.findall("structure/crystal/varray[@name='basis']/v")])
            sites = np.array([list(map(float, v.text.split())) for v in last.findall("structure/varray[@name='positions']/v")])
            signature = paw_signature(xml)
        elements = [r["element"] for r in signature]
        counts = [int(r["atomspertype"]) for r in signature]
        nfu = len(sites) // 4
        if dict(zip(elements, counts, strict=True)) != {"Li": 3*nfu, "N": nfu} or nfu not in (1, 2):
            raise ValueError("Unexpected composition or cell size")
        paws = [pool["Li_sv" if s == "Li" else s] for s in elements]
        for row, paw in zip(signature, paws, strict=True):
            if row["pseudopotential"] != paw["TITEL"] or row["valence"] != paw["ZVAL"]:
                raise ValueError("Expected source PAW differs from the available exact dataset")
        header = [f"Ideal {phase} Li3N archived cell", "1", *[" ".join(f"{v:.8f}" for v in r) for r in cell],
                  " ".join(elements), " ".join(map(str, counts)), "Direct", *[" ".join(f"{v:.8f}" for v in r) for r in sites]]
        poscar = ("\n".join(header)+"\n").encode()
        reciprocal = np.linalg.norm(2*np.pi*np.linalg.inv(cell).T, axis=1)
        for control, cutoff, spacing in (("reference", 1050, .20), ("cutoff", 1150, .20), ("kfine", 1050, .16)):
            mesh = (np.ceil(reciprocal/spacing).astype(int)).tolist()
            case = f"{phase}_{control}"
            numbers = dict(NELECT=14*nfu, EDIFF=1e-8, ENMAX=cutoff, IBRION=-1, NSW=0, ISPIN=1, ISMEAR=0, SIGMA=.05)
            files[f"{case}/POSCAR"] = poscar
            files[f"{case}/KPOINTS"] = ("Common reciprocal spacing limit\n0\nGamma\n" + " ".join(map(str, mesh))+"\n0 0 0\n").encode()
            settings = dict(numbers, ENCUT=cutoff, ALGO="Normal", GGA="PE", ISIF=2, ISYM=2, NELM=240,
                            PREC="Accurate", LASPH=".TRUE.", ADDGRID=".TRUE.", LREAL=".FALSE.",
                            LWAVE=".FALSE.", LCHARG=".FALSE.", KPAR=1, NCORE=1)
            del settings["ENMAX"]
            files[f"{case}/INCAR"] = "".join(f"{k} = {v}\n" for k,v in settings.items()).encode()
            configs.append(dict(case=case, material_id=phase + "_Li3N_ideal", phase=phase, control=control,
                                formula_units=nfu, ENCUT_eV=cutoff, mesh=mesh, runtime_parameters=numbers,
                                source_archive=source, source_audit_sha256=sha(audit_bytes),
                                source_XML_sha256=sha(xml), PAW_metadata=paws, expected_PAW_signature=signature,
                                spacing_A_inverse=spacing, historical_alpha_gamma_softmode=audit["gamma_soft_mode_flag"]))
        files[f"source_{phase}_vasprun.xml"] = xml
    for name in (DRIVER, "archive.py", "run_bulk_pilot.py", "normalize_VASP_text_inputs.py",
                 "crystal_level1_contract.py", "neb_raw_identity_contract.py"):
        payload = (TEMPLATE / name).read_bytes()
        if sha(payload) != template["files"][name]:
            raise ValueError(f"Approved helper changed: {name}")
        if name == DRIVER:
            code = payload.decode().replace('config["PAW_metadata"]', 'entry["PAW_metadata"]').replace(
                'config["expected_PAW_signature"]', 'entry["expected_PAW_signature"]')
            if 'entry["PAW_metadata"]' not in code or 'entry["expected_PAW_signature"]' not in code:
                raise ValueError("Failed to install phase-specific checks")
            compile(code, name, "exec")
            payload = code.encode()
        elif name == "archive.py":
            payload = payload.replace(TEMPLATE.name.encode(), NAME.encode())
        files[name] = payload
    output = dict(case=NAME, materials=configs, PAW_archive=template["PAW_archive"],
                  required_GPU_binary_sha256=template["required_GPU_binary_sha256"],
                  scope="Frozen ideal alpha and beta parents. Compare neutral E0 per Li3N under shared numerical controls; "
                        "no strict alpha equilibrium, vacancy-rich beta stability, interface, or phase kinetics claim.",
                  files={name:sha(data) for name,data in files.items()})
    files["manifest.json"] = (json.dumps(output, indent=2, allow_nan=False)+"\n").encode()
    batch = (TEMPLATE / "run.sbatch").read_text().replace(TEMPLATE.name, NAME).replace("sei_AgF_match", "sei_Li3N_poly")
    batch = batch.replace("0-4%1", "0-5%1").replace("AgF_same_frames_", "Li3N_polymorph_energy_")
    batch, count = re.subn(r"'[0-9a-f]{64}'", f"'{sha(files['manifest.json'])}'", batch)
    if count != 1:
        raise ValueError("Expected one Slurm manifest hash")
    files["run.sbatch"] = batch.encode()
    package = ROOT / "deployment" / NAME
    if package.exists():
        if any((package / name).read_bytes() != data for name, data in files.items()):
            raise ValueError("Existing package differs from the reconstructed inputs")
    else:
        for name, payload in files.items():
            path = package / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(payload)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
