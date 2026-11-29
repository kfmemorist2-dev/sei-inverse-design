"""Verify closed wave 3 scans and freeze geometry-only recovery."""
import argparse
import hashlib
import io
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from ase.io import read

from audit_closed_level1_GPU_case_v1 import audit_case, same_geometry
from crystal_level1_contract import gamma_mesh, static_difference
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from recorded_input_encoding_contract import require_recorded_LF_input

ROOT = Path(__file__).resolve().parents[1]
NAME = "crystal_cohort_wave3_carbonate_recovery_GPU_v1"
FOLLOWUP_NAME = "crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1"
REVIEW_NAME = "crystal_cohort_wave3_convergence_recovery_GPU_v1"
SOURCE = ROOT / "deployment/crystal_cohort_level1_GPU_wave3_v1"
RAW = ROOT / "results/resume_20261110_raw/crystal_cohort_level1_GPU_wave3_v1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def ase_poscar(data):
    return read(io.StringIO(data.decode()), format="vasp")


def verify_case(config, index, job, accounting, raw, cutoff_count):
    alias = f"195814_{index}"
    if accounting != f"{alias}|{job}|FAILED|1:0|gpu01":
        raise ValueError("Expected exact terminal failed array member")
    entry = config["materials"][index]
    receipt = json.loads((raw / f"job{job}.json").read_bytes())
    path = raw / f"job{job}.zip"
    if (receipt["index"], receipt["source_job"], receipt["array_job"], receipt["material_id"]) != (
        index, job, 195814, entry["material_id"]
    ) or receipt["worker_exit_code"] != 1 or receipt["scientific_admission"]:
        raise ValueError("Terminal archive identity differs")
    if sha(path.read_bytes()) != receipt["sha256"] or path.stat().st_size != receipt["bytes"]:
        raise ValueError("Terminal archive changed")
    source_poscar = (SOURCE / entry["POSCAR"]).read_bytes()
    atoms = ase_poscar(source_poscar)
    signature = [dict(atomspertype=atoms.get_chemical_symbols().count(e), element=e,
                      valence=p["ZVAL"], pseudopotential=p["TITEL"])
                 for e, p in zip(entry["species_order"], entry["PAW_metadata"])]
    prefix = f"campaigns/crystal_level1_GPU_wave3_v1/{entry['case']}/job_{job}/"
    with zipfile.ZipFile(path) as z:
        if z.read(prefix + "executed_driver.py") != (SOURCE / "run_crystal_cohort_level1_GPU_v1.py").read_bytes():
            raise ValueError("Wave 3 executed driver changed")
        if z.read("deployment/crystal_cohort_level1_GPU_wave3_v1/manifest.json") != (SOURCE / "manifest.json").read_bytes():
            raise ValueError("Archived manifest changed")
        state = json.loads(z.read(prefix + "status.json"))
        if state["source"] != entry or state["stage"] != "failed_requires_review" or "exit status 137" not in state["error"]:
            raise ValueError("Unexpected failure mode")
        rows = json.loads(z.read(prefix + "partial_result.json"))["points"]
        cuts = config["cutoffs_eV"][:cutoff_count]
        if [r["label"] for r in rows] != [f"cut{v}" for v in cuts] + ["kspacing_0.16"]:
            raise ValueError("Unexpected closed scan sequence")
        values = []
        for n, row in enumerate(rows):
            leaf = prefix + row["label"] + "/"
            xml, cont, pos = [z.read(leaf + name) for name in ("vasprun.xml", "CONTCAR", "POSCAR")]
            if sha(xml) != row["XML_sha256"] or sha(cont) != row["CONTCAR_sha256"]:
                raise ValueError("Closed output hashes differ")
            require_recorded_LF_input("POSCAR", source_poscar, pos, sha(source_poscar),
                                      json.loads(z.read(leaf + "input_text_encoding.json")))
            require_normal_gpu_termination(z.read(leaf + "OUTCAR"), z.read(leaf + "vasp.stdout"))
            require_same_paw(xml, signature)
            backend = json.loads(z.read(leaf + "GPU_backend.json"))
            if (backend["Slurm_job_id"] != str(job) or backend["CPU_fallback_allowed"]
                or backend["binary_sha256"] != config["required_GPU_binary_sha256"]):
                raise ValueError("Original GPU provenance differs")
            tree = ET.fromstring(xml)
            expected_cut = cuts[min(n, cutoff_count - 1)]
            expected_mesh = gamma_mesh(atoms.cell.array, .20 if n < cutoff_count else .16)
            expected = dict(NELECT=entry["NELECT"], ENMAX=expected_cut, EDIFF=1e-8, ISPIN=1,
                            ISYM=2, ISMEAR=0, SIGMA=.05, IBRION=-1, NSW=0, ISIF=2)
            def param(key):
                return tree.find(f"parameters//i[@name='{key}']").text.strip()
            if any(float(param(k)) != v for k, v in expected.items()) or param("GGA").upper() != "PE":
                raise ValueError("Actual frozen scan parameters differ")
            if any(param(k).upper() not in {"F","FALSE",".FALSE."} for k in ("LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR")):
                raise ValueError("Actual Hamiltonian differs")
            mesh = list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split()))
            if (mesh != expected_mesh or mesh != unshifted_gamma_mesh(z.read(leaf+"KPOINTS").decode())
                or row["kmesh"] != mesh or row["ENCUT_eV"] != expected_cut):
                raise ValueError("Actual frozen numerical settings differ")
            steps = tree.findall("calculation")
            if len(steps) != 1 or not 0 < len(steps[0].findall("scstep")) < int(param("NELM")):
                raise ValueError("Static SCF did not close")
            geometry = read(io.BytesIO(xml), format="vasp-xml")
            same_geometry(geometry, atoms)
            same_geometry(ase_poscar(cont), atoms)
            energy = float(steps[0].find("energy/i[@name='e_0_energy']").text)
            stress = np.array([[float(x) for x in v.text.split()] for v in steps[0].findall("varray[@name='stress']/v")]) * .1
            force = float(np.linalg.norm(geometry.get_forces(), axis=1).max())
            if (abs(row["energy_eV"]-energy)>1e-7 or abs(row["max_force_eV_A"]-force)>1e-7
                or not np.allclose(row["stress_GPa"],stress,rtol=0,atol=1e-7)):
                raise ValueError("Static energy or derivatives differ")
            values.append(dict(label=row["label"], XML_sha256=sha(xml), energy_eV=energy,
                               stress_GPa=stress.tolist(), max_force_eV_A=force, cut=expected_cut, mesh=mesh))
        differences = [static_difference(a,b,entry["atoms"]) for a,b in zip(values,values[1:])]
        if [v["accepted"] for v in differences] != [False] * (cutoff_count - 2) + [True, True]:
            raise ValueError("Adaptive stop choices could not be reproduced")
        if state["cutoff_eV"] != cuts[-1] or state["kmesh"] != values[-1]["mesh"]:
            raise ValueError("Failed relaxation settings differ from selected scan")
        failed = prefix + "relax1/"
        xml = z.read(failed + "vasprun.xml")
        seed = z.read(failed + "CONTCAR")
        closed = []
        try:
            for _, element in ET.iterparse(io.BytesIO(xml),events=("end",)):
                if element.tag == "calculation":
                    closed.append(element)
        except ET.ParseError:
            pass
        frames = read(io.BytesIO(xml),format="vasp-xml",index=":")
        if not closed or len(frames) != len(closed):
            raise ValueError("Ambiguous interrupted XML frame boundary")
        last = frames[-1]
        same_geometry(last, ase_poscar(seed))
        if last.get_chemical_symbols() != atoms.get_chemical_symbols():
            raise ValueError("Interrupted geometry species changed")
    proof = dict(source_job=job, source_array_index=index, scheduler_row=accounting,
                 source_archive=path.relative_to(ROOT).as_posix(), source_archive_sha256=receipt["sha256"],
                 closed_scan_raw_values=values, cutoff_control=differences[-2], kpoint_control=differences[-1],
                 selected_cutoff_eV=cuts[-1], selected_kmesh=values[-1]["mesh"],
                 seed_sha256=sha(seed), interrupted_XML_sha256=sha(xml),
                 seed_matches_last_complete_XML_geometry=True, complete_XML_frames=len(closed),
                 interrupted_energy_force_or_stress_admitted=False)
    return entry, proof, seed


def verify_review_case(job, review, accounting):
    receipt = ROOT / f"results/crystal_cohort_GPU_wave3_raw/job{job}/collection_receipt.json"
    proof = audit_case(ROOT, receipt, review=review)
    archived = proof["source_archive_receipt"]
    if archived["scheduler_row"] not in accounting:
        raise ValueError("Original job accounting differs from archive")
    if review == "numerical":
        gates = proof["final_controls"]
        if not all(proof["parent_gates"].values()) or gates["cutoff"]["accepted"] or not gates["kpoint"]["accepted"]:
            raise ValueError("Expected cutoff-only convergence failure")
        selection = proof["final_actual"]["final_cutoff_control"]
    else:
        selection = proof["parent_actual"]
    with zipfile.ZipFile(ROOT / archived["local_file"]) as bundle:
        seed = bundle.read(proof["restart_member"])
    if sha(seed) != proof["restart_sha256"]:
        raise ValueError("Audited geometry changed")
    proof.update(selected_cutoff_eV=selection["ENCUT_eV"], selected_kmesh=selection["kmesh"],
                 seed_sha256=sha(seed), cutoff_control=proof["initial_cutoff_control"],
                 kpoint_control=proof["initial_kpoint_control"])
    return proof["source_case"], proof, seed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--followup", action="store_true", help="Freeze the later carbonate and sulfate failures.")
    modes.add_argument("--review", action="store_true", help="Freeze the six completed convergence reviews.")
    args = parser.parse_args()
    followup = args.followup
    name = REVIEW_NAME if args.review else FOLLOWUP_NAME if followup else NAME
    raw = ROOT / "results/resume_20261111_wave3_failed" if followup else RAW
    cases = ((4,195918,5),(15,195940,4)) if followup else ((1,195851,5),(2,195906,5),(3,195917,5))
    config = json.loads((SOURCE / "manifest.json").read_bytes())
    original = json.loads((ROOT / "results/crystal_cohort_GPU_wave3_submission_v1.json").read_bytes())
    if sha((SOURCE / "manifest.json").read_bytes()) != original["package_manifest_sha256"]:
        raise ValueError("Submitted original manifest changed")
    for filename,digest in config["files"].items():
        if sha((SOURCE/filename).read_bytes()) != digest:
            raise ValueError("Submitted original file changed")
    accounting = subprocess.check_output(["ssh","-o","BatchMode=yes","battery-server",
        "sacct -X -j 195814 -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList"],text=True).splitlines()
    if args.review:
        reviews = [(195929,"relaxation"), (195948,"relaxation")]
        reviews.extend((job,"numerical") for job in (195930,195934,195938,195939))
        verified = [verify_review_case(job,review,accounting) for job,review in reviews]
    else:
        verified = [verify_case(config,i,j,next(row for row in accounting if row.startswith(f"195814_{i}|")),raw,n)
                    for i,j,n in cases]
    out = ROOT / "deployment" / name
    out.mkdir()
    entries = []
    for entry, proof, seed in verified:
        folder = out / entry["case"]
        folder.mkdir()
        shutil.copy2(SOURCE / entry["POSCAR"], out / entry["POSCAR"])
        shutil.copy2(SOURCE / entry["case"] / "source.cif", folder / "source.cif")
        (folder / "restart_seed_POSCAR").write_bytes(seed)
        (folder / "source_audit.json").write_text(json.dumps(proof,indent=2),encoding="utf-8")
        entries.append(dict(entry, recovery=proof))
    for p in SOURCE.glob("*.py"):
        payload = p.read_bytes()
        if p.name == "run_crystal_cohort_level1_GPU_v1.py":
            runner = payload.decode()
            runner = runner.replace("crystal_level1_GPU_wave3_v1",name).replace("NSW=240 if relax","NSW=8 if relax")
            start = runner.index("        mesh=gamma_mesh")
            stop = runner.index("        final_atoms=read",start)
            runner = runner[:start] + """        recovery=entry['recovery']
        cut=recovery['selected_cutoff_eV']
        mesh=recovery['selected_kmesh']
        cutoff_control=recovery['cutoff_control']
        kpoint_control=recovery['kpoint_control']
        position=package/entry['case']/'restart_seed_POSCAR'
        if sha(position)!=recovery['seed_sha256']:raise ValueError('Restart geometry changed')
        consecutive=0
        for index in range(1,41):
            result,position=point(f'relax_chunk_{index:02d}',position,cut,mesh,relax=True)
            passed=result['max_force_eV_A']<=.005 and float(abs(np.array(result['stress_GPa'])).max())<=.05
            consecutive=consecutive+1 if passed else 0
            if consecutive>=2:break
        else:
            state.update(stage='parent_requires_further_relaxation',parent=result);save(work/'status.json',state);return
""" + runner[stop:]
            compile(runner,p.name,"exec")
            payload = runner.encode()
        (out / p.name).write_bytes(payload)
    config.update(materials=entries, files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file()})
    (out / "manifest.json").write_text(json.dumps(config,indent=2),encoding="utf-8")
    print(json.dumps([(e["material_id"],e["recovery"]["selected_cutoff_eV"],e["recovery"]["selected_kmesh"]) for e in entries]))


if __name__ == "__main__":
    main()
