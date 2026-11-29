"""Reconstruct the two 80-atom Li2O endpoints from raw Slurm archives."""
import hashlib
import json
import subprocess
import tempfile
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar, Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from audit_vacancy_endpoints import identify_vacancy
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
CASE="Li2O_3x3x3_strict_endpoints_GPU_v1"
SOURCE=ROOT/"results/node_fail_recovery_20261118/Li2O_80atom"
OUTPUT=ROOT/"results/Li2O_80atom_endpoint_audit_20261120"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def replay(archive, prefix, label, before, cfg, signature, template, job, saved):
    names=("POSCAR","CONTCAR","INCAR","KPOINTS","OUTCAR","vasprun.xml","vasp.stdout","GPU_backend.json")
    with tempfile.TemporaryDirectory() as temp:
        leaf=Path(temp)
        for name in names:
            (leaf/name).write_bytes(archive.read(prefix+label+"/"+name))
        xml=(leaf/"vasprun.xml").read_bytes()
        endpoint=(leaf/"CONTCAR").read_bytes()
        assert sha(xml)==saved["XML_sha256"] and sha(endpoint)==saved["CONTCAR_sha256"]
        require_same_paw(xml,signature)
        outcar=(leaf/"OUTCAR").read_bytes()
        require_normal_gpu_termination(outcar,(leaf/"vasp.stdout").read_bytes())
        gpu=json.loads((leaf/"GPU_backend.json").read_bytes())
        assert gpu["Slurm_job_id"]==str(job) and not gpu["CPU_fallback_allowed"]
        assert gpu["binary_sha256"]==cfg["required_GPU_binary_sha256"] and gpu["CUDA_VISIBLE_DEVICES"]
        tree=ET.fromstring(xml)
        steps=tree.findall("calculation")
        runtime={v.attrib["name"]:v.text.strip() for v in tree.findall("parameters//i") if v.text}
        static=label=="final_static"
        expected=Incar(dict(template))
        expected.update(NSW=0 if static else cfg["steps_per_chunk"],IBRION=-1 if static else 2)
        assert Incar.from_file(leaf/"INCAR")==expected
        expected_runtime={"NELECT":cfg["NELECT"],"ENMAX":cfg["ENCUT_eV"],"IBRION":expected["IBRION"],"NSW":expected["NSW"],
                          "ISIF":2,"ISPIN":1,"ISMEAR":0,"ISYM":0,"NELM":expected["NELM"],"SIGMA":.05}
        assert all(float(runtime[k])==v for k,v in expected_runtime.items())
        assert runtime["GGA"].upper()=="PE"
        assert all(runtime[k].upper() in ("F","FALSE",".FALSE.") for k in ("LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR"))
        require_actual_ediff(outcar,cfg["EDIFF_eV"],runtime["EDIFF"])
        assert unshifted_gamma_mesh((leaf/"KPOINTS").read_text())==cfg["kmesh"]
        assert list(map(int,tree.findtext("kpoints/generation/v[@name='divisions']").split()))==cfg["kmesh"]
        assert 1<=len(steps)<=(1 if static else cfg["steps_per_chunk"])
        assert all(0<len(s.findall("scstep"))<int(runtime["NELM"]) for s in steps)
        seed=read(leaf/"POSCAR",format="vasp")
        geometry_equal(seed,before)
        actual=read(leaf/"vasprun.xml",format="vasp-xml")
        next_geometry=read(leaf/"CONTCAR",format="vasp")
        geometry_equal(actual,next_geometry)
        assert np.allclose(actual.cell.array,seed.cell.array,rtol=0,atol=1e-7)
        count = cfg.get("species_counts", [["Li", 53], ["O", 27]])
        assert actual.get_chemical_symbols()==[element for element, number in count for _ in range(number)]
        if static:
            geometry_equal(actual,seed)
        result=charge_and_result(leaf)
        assert result["NELECT"]==cfg["NELECT"] and result["charge_e"]==cfg["charge_e"]
        assert np.isfinite(result["forces_eV_A"]).all() and np.isfinite(result["stress_VASP_kbar"]).all()
        force=float(np.linalg.norm(result["forces_eV_A"],axis=1).max())
        assert abs(force-saved["max_force_eV_A"])<1e-7
        assert abs(result["energy_eV"]-saved["energy_eV"])<1e-7
        audit=dict(label=label,force_eV_A=force,energy_eV=result["energy_eV"],
                   ionic_steps=len(steps),XML_sha256=sha(xml),CONTCAR_sha256=sha(endpoint))
        payload={name:(leaf/name).read_bytes() for name in names} if static else None
        return audit,next_geometry,payload


def main():
    OUTPUT.mkdir(exist_ok=True)
    package=ROOT/"deployment"/CASE
    manifest=(package/"manifest.json").read_bytes()
    cfg=json.loads(manifest)
    parent=json.loads((package/"parent_audit.json").read_bytes())
    assert parent["strict_parent_geometry_passed"] and parent["raw_native_tensor_audit_passed"]
    assert parent["parent_CONTCAR_sha256"]==cfg["parent_CONTCAR_sha256"]==sha((package/"strict_parent_CONTCAR").read_bytes())
    perfect=Poscar.from_file(package/"perfect_reference_POSCAR").structure
    equivalence=SpacegroupAnalyzer(perfect,symprec=1e-5).get_symmetry_dataset().equivalent_atoms
    sites=[v["vacancy_audit"]["vacancy_site_in_pristine"] for v in cfg["materials"]]
    assert equivalence[sites[0]]==equivalence[sites[1]]
    accounting=subprocess.check_output(["ssh","battery-server",
        "sacct -X -j 196738 -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList"],text=True).splitlines()
    report={}
    signature=[dict(atomspertype=n,element=e,valence=p["ZVAL"],pseudopotential=p["TITEL"])
               for n,e,p in zip((53,27),("Li","O"),cfg["PAW_metadata"])]
    for entry,job in zip(cfg["materials"],(196887,196738)):
        case=entry["case"]
        archive_path=SOURCE/f"job{job}.zip"
        receipt=json.loads((SOURCE/f"job{job}.json").read_bytes())
        assert archive_path.stat().st_size==receipt["bytes"] and sha(archive_path.read_bytes())==receipt["sha256"]
        assert (receipt["source_job"],receipt["array_job"],receipt["index"],receipt["material_id"],receipt["worker_exit_code"])==(
            job,196738,entry["index"],entry["material_id"],0)
        expected=f"196738_{entry['index']}|{job}|COMPLETED|0:0|"
        scheduler=next(row for row in accounting if row.startswith(expected))
        with zipfile.ZipFile(archive_path) as archive:
            names=archive.namelist()
            assert len(names)==len(set(names)) and not any(Path(n).name in {"POTCAR","WAVECAR","CHGCAR","CHG"} for n in names)
            base=f"deployment/{CASE}/"
            assert archive.read(base+"manifest.json")==manifest
            for name,digest in cfg["files"].items():
                assert sha(archive.read(base+name))==digest==sha((package/name).read_bytes())
            exporter="archive_Li2O_3x3x3_strict_endpoints_GPU_v1.py"
            assert archive.read("scripts/"+exporter)==(ROOT/"scripts"/exporter).read_bytes()
            prefix=f"campaigns/{CASE}/{case}/job_{job}/"
            driver="run_Li2O_3x3x3_strict_endpoints_GPU_v1.py"
            assert archive.read(prefix+"executed_driver.py")==archive.read(base+driver)
            status=json.loads(archive.read(prefix+"status.json"))
            assert status["entry"]==entry and status["job"]==str(job) and status["package_manifest_sha256"]==sha(manifest)
            assert status["stage"]=="closed_requires_independent_raw_audit"
            points=json.loads(archive.read(prefix+"partial_result.json"))
            labels=[r["label"] for r in points]
            assert labels==[f"relax_chunk_{i:02d}" for i in range(1,len(points))]+["final_static"]
            geometry=read(package/entry["POSCAR"],format="vasp")
            template=Incar.from_file(package/case/"INCAR")
            audits=[]
            consecutive=0
            for saved in points:
                lbl=saved["label"]
                assert (consecutive==2)==(lbl=="final_static")
                proof,geometry,payload=replay(archive,prefix,lbl,geometry,cfg,signature,template,job,saved)
                consecutive=consecutive+1 if proof["force_eV_A"]<=cfg["force_limit_eV_A"] else 0
                audits.append(proof)
            assert audits[-1]["force_eV_A"]<=cfg["force_limit_eV_A"]
            vacancy=identify_vacancy(perfect,AseAtomsAdaptor.get_structure(geometry))
            assert vacancy["vacancy_site_in_pristine"]==entry["vacancy_audit"]["vacancy_site_in_pristine"]
            output=OUTPUT/case
            output.mkdir(exist_ok=True)
            for name,data in payload.items():
                (output/name).write_bytes(data)
            report[case]=dict(scheduler=scheduler,archive_sha256=receipt["sha256"],vacancy=vacancy,stages=audits)
    delta=report["final"]["stages"][-1]["energy_eV"]-report["initial"]["stages"][-1]["energy_eV"]
    result=dict(endpoint_pair=report,delta_final_minus_initial_eV=delta,equivalent_sites_energy_gate_eV=.0005,
                ready_for_pilot_NEB=abs(delta)<=.0005,manifest_sha256=sha(manifest),migration_barrier_eV=None)
    (OUTPUT/"audit.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    print(json.dumps(dict(delta=delta,ready=result["ready_for_pilot_NEB"],
                          forces={k:v["stages"][-1]["force_eV_A"] for k,v in report.items()})))


if __name__=="__main__":
    main()
