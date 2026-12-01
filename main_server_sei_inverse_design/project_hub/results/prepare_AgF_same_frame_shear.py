"""Freeze GPU PBE inputs from the archived HSE06 xz shear frames."""

import json
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

from audit_AgF_HSE_shear_observables import HSE, PREFIX, ROOT, matrix, replay, sha
from neb_raw_identity_contract import paw_signature


NAME = "AgF_PBE_same_HSE_frames_GPU_v1"
TEMPLATE = ROOT / "deployment/AgF_PBE_on_HSE_parent_shear_GPU_v1"
DRIVER = "run_AgF_PBE_shear_controls_GPU_v1.py"
REMOTE = "<MAIN_SERVER_ROOT>/sei_inverse_design"
LATTICE = "structure/crystal/varray[@name='basis']"
POSITIONS = "structure/varray[@name='positions']"


def build():
    historical = json.loads(HSE.read_bytes())
    receipt = historical["source_archive_receipt"]
    archive_path = ROOT / receipt["local_file"]
    if sha(archive_path.read_bytes()) != receipt["sha256"]:
        raise ValueError("HSE06 raw archive digest differs")
    template = json.loads((TEMPLATE / "manifest.json").read_bytes())
    files, entries, references = {}, [], []
    parameters = ("NELECT", "EDIFF", "ENMAX", "ISPIN", "ISMEAR", "SIGMA", "ISYM", "NBANDS",
                  "NGX", "NGY", "NGZ", "NGXF", "NGYF", "NGZF")
    with ZipFile(archive_path) as archive:
        for stage, amplitude in (("elastic_halfstep", .0075), ("elastic", .015)):
            prefix = PREFIX + stage + "/"
            xml = archive.read(prefix + "vasprun.xml")
            prior, = [r for r in historical["closed_stages"] if r["stage"] == stage]
            if sha(xml) != prior["XML_sha256"] or not prior["all_SCF_steps_verified"]:
                raise ValueError("Source differs from the verified HSE06 run")
            if paw_signature(xml) != template["expected_PAW_signature"]:
                raise ValueError("Source PAW differs from the approved PBE dataset")
            tree = ET.fromstring(xml)
            atomic_symbols = [r.find("c").text.strip() for r in tree.findall("atominfo/array[@name='atoms']/set/rc")]
            if atomic_symbols != ["Ag", "F"]:
                raise ValueError("Source atom ordering changed")
            numeric = {k: float(tree.find(f"parameters//i[@name='{k}']").text) for k in parameters}
            shear, = [r for r in replay(xml, amplitude) if r["plane"] == "xz"]
            kpoints = archive.read(prefix + "KPOINTS")
            frames = tree.findall("calculation")
            numbers = dict(numeric, EDIFF=1e-8, IBRION=-1, NSW=0)
            comparison = dict(stage=stage, XML_sha256=sha(xml), HSE_runtime_parameters=numeric, **shear)
            references.append(comparison)
            for sign, index in zip(("minus", "center", "plus"), shear["XML_indices_zero_based"], strict=True):
                frame = frames[index]
                cell, sites = matrix(frame, LATTICE, (3, 3)), matrix(frame, POSITIONS, (2, 3))
                generation = frame.find("kpoints/generation")
                mesh = list(map(int, generation.find("v[@name='divisions']").text.split()))
                if (mesh != [6, 6, 6] or generation.get("param") != "Gamma"
                        or any(map(float, generation.find("v[@name='usershift']").text.split()))):
                    raise ValueError("Unexpected source k mesh")
                lines = ["AgF archived HSE06 frame", "1", *[" ".join(f"{v:.8f}" for v in row) for row in cell],
                         "Ag F", "1 1", "Direct", *[" ".join(f"{v:.8f}" for v in row) for row in sites]]
                poscar = ("\n".join(lines) + "\n").encode()
                settings = dict(numbers, ENCUT=numbers["ENMAX"], ALGO="Normal", GGA="PE", ISIF=2,
                                NELM=240, PREC="Accurate", LASPH=".TRUE.", ADDGRID=".TRUE.",
                                LREAL=".FALSE.", LWAVE=".FALSE.", LCHARG=".FALSE.", KPAR=1, NCORE=1)
                del settings["ENMAX"]
                incar = "".join(f"{k} = {format(v, 'g') if isinstance(v, float) else v}\n" for k, v in settings.items()).encode()
                if sign == "center" and entries:
                    if stage == "elastic" and any(files[f"elastic_halfstep_center/{key}"] != value
                                                  for key, value in (("POSCAR", poscar), ("INCAR", incar), ("KPOINTS", kpoints))):
                        raise ValueError("A shared center requires identical archived geometry and input settings")
                    if stage == "elastic":
                        continue
                case = f"{stage}_{sign}"
                for key, payload in (("POSCAR", poscar), ("INCAR", incar), ("KPOINTS", kpoints)):
                    files[f"{case}/{key}"] = payload
                strain = np.linalg.solve(matrix(frames[0], LATTICE, (3, 3)), cell).T[0, 2]
                entries.append(dict(case=case, material_id="AgF", sign=sign, stage=stage, source_frame=index,
                                    amplitude=float(strain), ENCUT_eV=numeric["ENMAX"], mesh=mesh,
                                    runtime_parameters=numbers, source_HSE_XML_sha256=sha(xml)))
            files[f"source_{stage}_vasprun.xml"] = xml
    if len(entries) != 5:
        raise ValueError("Expected four displaced frames and one reference frame")
    for name in (DRIVER, "run_bulk_pilot.py", "normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                 "neb_raw_identity_contract.py", "archive.py"):
        payload = (TEMPLATE / name).read_bytes()
        if sha(payload) != template["files"][name]:
            raise ValueError(f"Frozen helper changed: {name}")
        if name == DRIVER:
            code = payload.decode().replace('for key, expected in dict(NELECT=18, EDIFF=1e-8, ENMAX=entry["ENCUT_eV"],\n                              IBRION=-1, NSW=0, ISPIN=1).items():',
                                            'for key, expected in entry["runtime_parameters"].items():')
            if 'entry["runtime_parameters"].items()' not in code:
                raise ValueError("Runtime checks were not installed")
            compile(code, name, "exec")
            payload = code.encode()
        if name == "archive.py":
            code = payload.decode().replace("AgF_PBE_on_HSE_parent_shear_GPU_v1", NAME)
            compile(code, name, "exec")
            payload = code.encode()
        files[name] = payload
    config = {key: template[key] for key in ("expected_PAW_signature", "PAW_metadata", "PAW_archive", "required_GPU_binary_sha256")}
    config.update(case=NAME, materials=entries, HSE_reference=references, source_archive=receipt,
                  files={name: sha(data) for name, data in files.items()}, scientific_admission=False,
                  scope="Matched archived geometries, PAW and specified discretization. Static PBE regenerates its "
                        "basis and differs in electronic minimizer, convergence threshold, and execution backend.")
    files["manifest.json"] = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    batch = (TEMPLATE / "run.sbatch").read_text(encoding="utf-8").replace("AgF_PBE_on_HSE_parent_shear_GPU_v1", NAME)
    batch = batch.replace("--job-name=sei_AgF_geom", "--job-name=sei_AgF_match").replace("--array=0-2%1", "--array=0-4%1")
    batch = batch.replace("AgF_parent_shear_", "AgF_same_frames_")
    batch, replacements = re.subn(r"'[0-9a-f]{64}'", f"'{sha(files['manifest.json'])}'", batch)
    if replacements != 1 or f"{REMOTE}/deployment/{NAME}" not in batch:
        raise ValueError("Slurm script manifest verification differs")
    files["run.sbatch"] = batch.encode()
    package = ROOT / "deployment" / NAME
    if package.exists():
        if any((package / name).read_bytes() != data for name, data in files.items()):
            raise ValueError("Existing package was changed")
    else:
        for name, payload in files.items():
            path = package / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(payload)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    build()
