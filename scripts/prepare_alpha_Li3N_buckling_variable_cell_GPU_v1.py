"""Freeze alpha-Li3N zero-pressure paired relaxation from verified geometries."""
from pathlib import Path
import hashlib
import io
import json
import zipfile

import numpy as np
from ase.io import read

from audit_alpha_buckling_restart_v2 import audit

ROOT = Path(__file__).resolve().parents[1]
CASE = "alpha_Li3N_buckling_variable_cell_GPU_v1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    source = ROOT / "results/dedicated_checkpoints/20261110T203855Z/manifest.json"
    previous = ROOT / "results/dedicated_checkpoints/20261107T132730Z/manifest.json"
    saved = (ROOT / "results/alpha_buckling_restart_complete_raw_audit_20261111.json").read_bytes()
    proof = audit(source, previous)
    reference = json.loads(saved)
    proof.pop("checked_utc")
    reference.pop("checked_utc")
    if proof != reference or not proof["strict_stationary_geometry_gate_passed"]:
        raise ValueError("Buckled source did not reproduce acceptance")
    with zipfile.ZipFile(source.parent / proof["source_checkpoint"]["local_file"]) as z:
        n = next(n for n in z.namelist() if n.endswith("/ionic_relaxation_raw.zip"))
        with zipfile.ZipFile(io.BytesIO(z.read(n))) as raw:
            seed, xml = raw.read("CONTCAR"), raw.read("vasprun.xml")
    if sha(seed) != proof["CONTCAR_sha256"] or sha(xml) != proof["XML_sha256"]:
        raise ValueError("Actual buckled source changed")
    precision = ROOT / "deployment/alpha_Li3N_softmode_precision_v1"
    center = (precision / "joint_center/POSCAR").read_bytes()
    config0 = json.loads((precision / "manifest.json").read_bytes())
    if sha(center) != config0["files"]["joint_center/POSCAR"]:
        raise ValueError("Matched center changed")
    frames = [read(io.StringIO(b.decode()), format="vasp") for b in (seed, center)]
    if any(a.get_chemical_symbols() != ["Li", "Li", "Li", "N"] for a in frames) or not np.allclose(
        frames[0].cell, frames[1].cell, rtol=0, atol=1e-7
    ):
        raise ValueError("Paired neutral seed cell or species changed")
    base = ROOT / "deployment/crystal_cohort_level1_GPU_wave5_v1"
    config = json.loads((base / "manifest.json").read_bytes())
    report = (ROOT / "results/crystal_catalog_PAW/job_195813/report.json").read_bytes()
    if sha(report) != config["PAW_metadata_report_sha256"]:
        raise ValueError("PAW inventory changed")
    paws = {p["species"]: p for p in json.loads(report)["PAW_metadata"]}
    parent_config = json.loads((ROOT / "deployment/alpha_Li3N_buckling_restart_v2/manifest.json").read_bytes())
    out = ROOT / "deployment" / CASE
    out.mkdir()
    (out / "source_relaxation_audit.json").write_bytes(saved)
    (out / "source_buckled_vasprun.xml").write_bytes(xml)
    entries = []
    for label, data in (("buckled", seed), ("center", center)):
        folder = out / label
        folder.mkdir()
        (folder / "POSCAR").write_bytes(data)
        entries.append(dict(case=label, material_id="project:alpha_Li3N_" + label, formula="Li3N",
                            POSCAR=label + "/POSCAR", atoms=4, NELECT=14, species_order=["Li", "N"],
                            PAW_metadata=[paws["Li_sv"], paws["N"]], source_geometry_sha256=sha(data)))
    for path in base.glob("*.py"):
        data = path.read_bytes()
        if path.name == "run_crystal_cohort_level1_GPU_v1.py":
            runner = data.decode().replace("crystal_level1_GPU_wave5_v1", CASE)
            runner = runner.replace("from ase.io import read", "from ase.io import read\nfrom vasp_runtime_precision_contract import require_actual_ediff\nimport xml.etree.ElementTree as ET")
            runner = runner.replace("EDIFF=1e-8", "EDIFF=1e-9").replace("ISYM=2", "ISYM=0")
            runner = runner.replace("NSW=240 if relax", "NSW=8 if relax").replace("POTIM=.2,EDIFFG=-.003", "POTIM=.15,EDIFFG=-.0001,PSTRESS=0")
            runner = runner.replace("        save(work/'paw_metadata.json',expected)", """        if sha(potcar)!=manifest['expected_combined_PAW_sha256']:raise ValueError('Parent PAW differs')
        save(work/'paw_metadata.json',expected)""")
            runner = runner.replace("            quantum=charge_and_result(folder)", """            tree=ET.parse(folder/'vasprun.xml')
            require_actual_ediff((folder/'OUTCAR').read_bytes(),1e-9,tree.find("parameters//i[@name='EDIFF']").text.strip())
            if not 1<=len(tree.findall('calculation'))<=(8 if relax else 1):raise ValueError('Ionic cap exceeded')
            quantum=charge_and_result(folder)""")
            start = runner.index("        mesh=gamma_mesh")
            stop = runner.index("        final_atoms=read", start)
            runner = runner[:start] + """        cut=1150;mesh=[17,17,15]
        position=source;consecutive=0
        for index in range(1,41):
            result,position=point(f'relax_chunk_{index:02d}',position,cut,mesh,relax=True)
            good=result['max_force_eV_A']<=.0001 and float(abs(np.array(result['stress_GPa'])).max())<=.05
            consecutive=consecutive+1 if good else 0
            if consecutive>=2:break
        else:
            state.update(stage='parent_requires_further_relaxation',parent=result);save(work/'status.json',state);return
""" + runner[stop:]
            runner = runner.replace("fine=[max(a+1,b) for a,b in zip(mesh,gamma_mesh(final_atoms.cell.array,.128))]",
                                    "fine=[max(a+1,b) for a,b in zip(mesh,[21,21,19])]")
            runner = runner.replace("final['max_force_eV_A']<=.005", "final['max_force_eV_A']<=.0001")
            runner = runner.replace("initial_cutoff_control=cutoff_control,initial_kpoint_control=kpoint_control,",
                                    "initial_cutoff_control=None,initial_kpoint_control=None,")
            compile(runner, path.name, "exec")
            data = runner.encode()
        (out / path.name).write_bytes(data)
    helper = ROOT / "scripts/vasp_runtime_precision_contract.py"
    (out / helper.name).write_bytes(helper.read_bytes())
    config.update(materials=entries, cutoffs_eV=[1150], force_gate_eV_A=.0001, deferred=[],
                  expected_combined_PAW_sha256=parent_config["expected_PAW_sha256"],
                  method_scope="Paired zero-pressure branch; final same-geometry cutoff and k controls. No phase stability admission.",
                  files={p.relative_to(out).as_posix(): sha(p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file()})
    (out / "manifest.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
    print(sha((out / "manifest.json").read_bytes()))


if __name__ == "__main__":
    main()
