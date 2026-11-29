"""Freeze a GPU control with identical restart orbitals and two basis policies."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "deployment/Li2C2O4_isolated_static_GPU_v1"
TARGET = ROOT / "deployment/Li2C2O4_basis_control_GPU_v1"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def control_driver(replay):
    replay = replay.replace(
        'def compare(folder, point, config):',
        'def compare(folder, point, config, incar_name="INCAR"):',
    ).replace(
        'else name\n        executed',
        'else incar_name if name == "INCAR" else name\n        executed',
    )
    begin = replay.index('        pairs = set(config["first_parity_pair_XML_blocks"])')
    end = replay.index("    except Exception as error:", begin)
    trial = """        parent = work / "parent"
        tasks = [(parent, "parent_POSCAR", "parent_INCAR", 0, None)]
        for point in config["points"]:
            block = point["source_xml_block_one_based"]
            for mode in (1, 2):
                tasks.append((work / f"block_{block:02d}_restart_{mode}", point["POSCAR"],
                              f"restart_{mode}_INCAR", mode, point))
        wavecar = parent / "WAVECAR"
        for folder, geometry, incar, mode, point in tasks:
            folder.mkdir()
            mem = int(re.search(r"(?m)^MemAvailable:\\s+(\\d+)", Path("/proc/meminfo").read_text())[1])
            (folder / "gpu_resources.txt").write_text(f"MemAvailable_kib_before_start={mem}\\n")
            if mem < 40 * 1024**2:
                raise RuntimeError("Less than 40 GiB host memory available")
            shutil.copy2(PACKAGE / "KPOINTS", folder / "KPOINTS")
            shutil.copy2(PACKAGE / incar, folder / "INCAR")
            if mode:
                os.link(wavecar, folder / "WAVECAR")
            state.update(stage="running_single_static", active=folder.name)
            save(work / "status.json", state)
            run(folder, PACKAGE / geometry, potcar)
            xml = (folder / "vasprun.xml").read_bytes()
            root = ET.fromstring(xml)
            if int(root.findtext("parameters//i[@name='ISTART']")) != mode:
                raise ValueError(f"VASP did not use requested ISTART={mode}")
            outcar = (folder / "OUTCAR").read_bytes()
            require_normal_gpu_termination(outcar, (folder / "vasp.stdout").read_bytes())
            require_same_paw(xml, config["expected_PAW_signature"])
            counts = [int(x) for x in re.findall(
                rb"(?m)^\\s*k-point\\s+\\d+\\s*:[^\\r\\n]*plane waves:\\s*(\\d+)", outcar)]
            if len(counts) != 155:
                raise ValueError("Missing per-k-point basis counts")
            if mode == 0:
                if not wavecar.is_file() or not wavecar.stat().st_size or counts[0] != config["parent_gamma_plane_waves"]:
                    raise ValueError("Parent WAVECAR or basis is invalid")
                parent_counts = counts
                state.update(parent_plane_wave_counts=counts, parent_wavecar_bytes=wavecar.stat().st_size)
                continue
            if mode == 2 and counts != parent_counts:
                raise ValueError("Fixed basis differs from parent")
            if mode == 1 and counts[0] != config["cold_static_gamma_plane_waves"][str(point["source_xml_block_one_based"])]:
                raise ValueError("Constant-cutoff basis differs from cold run")
            result = compare(folder, point, config, incar)
            result.update(actual_ISTART=mode, plane_wave_counts=counts)
            state["points"].append(result)
            save(work / "status.json", state)
        state.update(stage="closed_requires_independent_raw_audit")
"""
    replay = replay[:begin] + trial + replay[end:]
    return replay.replace('work.glob("block_*/*")', 'work.glob("*/*")').encode()


def build():
    manifest = json.loads((SOURCE / "manifest.json").read_bytes())
    inputs = {}
    for name in (
        "KPOINTS", "parent_POSCAR", "strain_02_POSCAR", "strain_03_POSCAR",
        "neb_raw_identity_contract.py", "normalize_VASP_text_inputs.py",
        "queue_dedicated_DFT_parity.py", "run_bulk_pilot.py",
    ):
        data = (SOURCE / name).read_bytes()
        if digest(data) != manifest["files"][name]:
            raise ValueError(f"Frozen source differs: {name}")
        inputs[name] = data
    replay = (SOURCE / "oxalate_clamped_replay_gpu.py").read_bytes()
    if digest(replay) != manifest["files"]["oxalate_clamped_replay_gpu.py"]:
        raise ValueError("Frozen source replay helper differs")
    driver = control_driver(replay.decode().replace("\r\n", "\n"))
    compile(driver, "run_oxalate_basis_control.py", "exec")
    inputs["run_oxalate_basis_control.py"] = driver
    original_incar = (SOURCE / "INCAR").read_bytes()
    if digest(original_incar) != manifest["files"]["INCAR"]:
        raise ValueError("Frozen source INCAR differs")
    base = original_incar.decode().replace("\r\n", "\n")
    if base.count("LWAVE = False") != 1 or any(
        row.partition("=")[0].strip() in {"ISTART", "ICHARG"} for row in base.splitlines()
    ):
        raise ValueError("Unexpected original restart defaults")
    inputs["parent_INCAR"] = (base.replace("LWAVE = False", "LWAVE = True") + "ISTART = 0\nICHARG = 2\n").encode()
    for restart in (1, 2):
        inputs[f"restart_{restart}_INCAR"] = (base + f"ISTART = {restart}\nICHARG = 0\n").encode()
    manifest.update(
        case=TARGET.name,
        points=[point for point in manifest["points"] if point["source_xml_block_one_based"] in (2, 3)],
        task_scope="Compare constant-cutoff and fixed-parent-basis GPU replays from the same parent WAVECAR",
        previous_static_job=200042,
        parent_gamma_plane_waves=13873,
        cold_static_gamma_plane_waves={"2": 14051, "3": 13677},
        files={name: digest(data) for name, data in inputs.items()},
    )
    manifest.pop("first_parity_pair_XML_blocks")
    payload = (json.dumps(manifest, indent=2, allow_nan=False) + "\n").encode()
    inputs["manifest.json"] = payload
    batch = (
        (SOURCE / "run.sbatch").read_text().replace(SOURCE.name, TARGET.name)
        .replace("oxalate_clamped_replay_gpu.py", "run_oxalate_basis_control.py")
        .replace("sei_oxalate_replay", "sei_oxalate_basis")
        .replace("oxalate_static_replay_", "oxalate_basis_")
    )
    lines = ["export SEI_REPLAY_MANIFEST_SHA256=" + digest(payload)
             if line.startswith("export SEI_REPLAY_MANIFEST_SHA256=") else line for line in batch.splitlines()]
    inputs["run.sbatch"] = ("\n".join(lines) + "\n").encode()
    if TARGET.exists():
        if any((TARGET / name).read_bytes() != data for name, data in inputs.items()):
            raise ValueError("Existing package differs")
    else:
        TARGET.mkdir()
        for name, data in inputs.items():
            (TARGET / name).write_bytes(data)
    print(digest(payload))


if __name__ == "__main__":
    build()
