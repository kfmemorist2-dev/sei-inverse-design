"""Sample immutable closed calls in the ongoing alumina restart."""

import json
import subprocess
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_Ag2S_polymorph_relaxation_20261121 import ROOT, max_component, sample, sha
from audit_live_carbonate_precision_checkpoints import REMOTE, remote

PACKAGE = "sei_cause_repair_wave4_20261116_node_fail_20261118"
MATERIAL = "Al2O3_COD_4002418"
JOB = "197052"
WORK = f"{REMOTE}/campaigns/{PACKAGE}/{MATERIAL}/job_{JOB}"
OUT = ROOT / "results/Al2O3_COD_4002418_checkpoint_audit_20261121"
FILES = ("POSCAR", "CONTCAR", "INCAR", "vasprun.xml", "OUTCAR", "vasp.stdout", "GPU_backend.json")


def select(points):
    recent = max(len(points) - 20, 0)
    return sorted({0, min(range(len(points)), key=lambda i: points[i]["max_force_eV_A"]),
                   min(range(len(points)), key=lambda i: points[i]["energy_eV"]),
                   recent, len(points) - 1})


def capture(path):
    history = remote(f"cat {WORK}/partial_result.json")
    rows = relaxation(history)
    meta = {name: remote(f"cat {WORK}/{name}") for name in ("status.json", "paw_metadata.json")}
    scheduler = remote(f"sacct -X -n -P -j {JOB} -o JobIDRaw,State,NodeList")
    with tempfile.TemporaryDirectory(prefix="alumina_") as temp:
        stage = Path(temp)
        commands = [f'lcd "{stage.as_posix()}"']
        for index in select(rows):
            folder = rows[index]["label"]
            (stage / folder).mkdir()
            commands.extend(f"get {WORK}/{folder}/{name} {folder}/{name}" for name in FILES)
        subprocess.run(["sftp", "-q", "-o", "BatchMode=yes", "-b", "-", "battery-server"],
                       input="\n".join(commands) + "\n", text=True, check=True, stdout=subprocess.DEVNULL)
        if relaxation(remote(f"cat {WORK}/partial_result.json"))[:len(rows)] != rows:
            raise ValueError("Live calculation changed an already closed relaxation call")
        with zipfile.ZipFile(path, "x", compression=zipfile.ZIP_DEFLATED) as raw:
            raw.writestr("partial_result.json", history)
            raw.writestr("scheduler.txt", scheduler)
            for name, data in meta.items():
                raw.writestr(name, data)
            for member in sorted(stage.glob("*/*")):
                raw.write(member, member.relative_to(stage).as_posix())


def relaxation(raw):
    rows = [row for row in json.loads(raw)["points"] if row["label"].startswith("relax_chunk_")]
    if not rows or [r["label"] for r in rows] != [f"relax_chunk_{i:03d}" for i in range(1, len(rows) + 1)]:
        raise ValueError("Expected a nonempty and contiguous relaxation history")
    return rows


def replay(path):
    package = ROOT / "deployment" / PACKAGE
    manifest = (package / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    entry, = [row for row in cfg["materials"] if row["case"] == MATERIAL]
    restart = (package / entry["restart_POSCAR"]).read_bytes()
    if sha(restart) != entry["node_fail_source"]["seed_sha256"]:
        raise ValueError("The geometry-only restart differs from the archived seed")
    start = Structure.from_str(restart.decode(), fmt="poscar")
    species = [site.specie.symbol for site in start]
    with zipfile.ZipFile(path) as raw:
        state = json.loads(raw.read("status.json"))
        assert state["package_manifest_sha256"] == sha(manifest) and state["source"] == entry
        assert state["Slurm_job"] == JOB and not state["CPU_scientific_fallback"]
        record, = [line.split("|") for line in raw.read("scheduler.txt").decode().splitlines()
                   if line.split("|")[0] == JOB]
        assert record[2].startswith("gpu")
        paw = json.loads(raw.read("paw_metadata.json"))
        signature = [dict(atomspertype=species.count(element), element=element,
                          valence=record["ZVAL"], pseudopotential=record["TITEL"])
                     for element, record in zip(entry["species_order"], paw, strict=True)]
        rows = relaxation(raw.read("partial_result.json"))
        audit = []
        for index in select(rows):
            row = rows[index]
            prefix = row["label"] + "/"
            seed = raw.read(prefix + "POSCAR")
            expected = sha(restart) if index == 0 else rows[index - 1]["CONTCAR_sha256"]
            assert sha(seed) == expected
            result, _, geometry = sample(raw, prefix, row, state, cfg, signature, seed, species)
            result["cell_lengths_A"] = list(geometry.lattice.abc)
            result["spacegroups"] = {str(tol): SpacegroupAnalyzer(geometry, symprec=tol).get_space_group_number()
                                     for tol in (0.001, 0.01, 0.05)}
            result["volume_ratio_to_recovery_seed"] = geometry.volume / start.volume
            audit.append(result)
        last = rows[-1]
        recent = rows[max(len(rows)-20, 0)]
        force = np.array([row["max_force_eV_A"] for row in rows])
        stress = np.array([max_component(np.asarray(row["stress_GPa"])) for row in rows])
    return dict(
        job=JOB, scheduler_state_at_capture=record[1], scheduler_node=record[2],
        raw_checkpoint_sha256=sha(path.read_bytes()), samples=audit,
        closed_relaxation_calls=len(rows), remaining_calls_before_cap=160-len(rows),
        best_force_eV_A=float(force.min()), best_force_point=rows[int(force.argmin())]["label"],
        points_meeting_force_and_stress=int(((force <= cfg["force_gate_eV_A"])
                                         & (stress <= cfg["residual_stress_gate_GPa"])).sum()),
        stress_gate_GPa=cfg["residual_stress_gate_GPa"], force_gate_eV_A=cfg["force_gate_eV_A"],
        recent_force_change_eV_A=last["max_force_eV_A"]-recent["max_force_eV_A"],
        recent_energy_change_eV_atom=(last["energy_eV"]-recent["energy_eV"])/len(species),
        last_worker_point=last, parent_admitted=False, current_run_interrupted=False,
    )


def main():
    OUT.mkdir(exist_ok=True)
    path = OUT / "selected_closed_calls.zip"
    if not path.exists():
        capture(path)
    report = replay(path)
    (OUT / "analysis.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print({key: value for key, value in report.items() if key not in ("samples", "last_worker_point")})


if __name__ == "__main__":
    main()
