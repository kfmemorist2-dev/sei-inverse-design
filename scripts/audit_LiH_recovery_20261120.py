"""Independently verify the LiH reference recovered before its worker's node failure."""
import hashlib
import json
import subprocess
import tempfile
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar

from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from crystal_level1_contract import gamma_mesh, static_difference
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
CASE="LiH_residual_stress_recovery_GPU_20261117"
OUT=ROOT/"results/LiH_recovery_audit_20261120"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def observe(z, prefix, row, previous, cfg, signature, job):
    label=row["label"]
    with tempfile.TemporaryDirectory() as tmp:
        leaf=Path(tmp)
        for name in ("POSCAR","CONTCAR","INCAR","KPOINTS","vasprun.xml","OUTCAR","vasp.stdout","GPU_backend.json"):
            (leaf/name).write_bytes(z.read(f"{prefix}{label}/{name}"))
        xml=(leaf/"vasprun.xml").read_bytes()
        cont=(leaf/"CONTCAR").read_bytes()
        assert sha(xml)==row["XML_sha256"] and sha(cont)==row["CONTCAR_sha256"]
        require_same_paw(xml,signature)
        outcar=(leaf/"OUTCAR").read_bytes()
        require_normal_gpu_termination(outcar,(leaf/"vasp.stdout").read_bytes())
        backend=json.loads((leaf/"GPU_backend.json").read_bytes())
        assert backend["Slurm_job_id"]==str(job) and backend["binary_sha256"]==cfg["required_GPU_binary_sha256"]
        assert backend["CUDA_VISIBLE_DEVICES"] and not backend["CPU_fallback_allowed"]
        tree=ET.fromstring(xml)
        tags={v.attrib["name"]:v.text.strip() for v in tree.findall("parameters//i") if v.text}
        inc=Incar.from_file(leaf/"INCAR")
        relax=label.startswith("relax_chunk_")
        keys=dict(IBRION=2 if relax else -1,NSW=2 if relax else 0,ISIF=3 if relax else 2,
                  EDIFFG=0 if relax else -.003,ISPIN=1,ISMEAR=0,ISYM=2,NELECT=4,
                  NELM=160,SIGMA=.05,POTIM=.1)
        assert all(float(tags[k])==v and inc[k]==v for k,v in keys.items())
        assert tags["GGA"].upper()=="PE" and str(inc["GGA"]).upper()=="PE"
        assert inc["ADDGRID"] and inc["LASPH"] and not inc["LREAL"] and inc["ALGO"]=="Normal"
        assert all(tags[k].upper() in ("F","FALSE",".FALSE.") for k in ("LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR"))
        assert inc["EDIFF"]==1e-9
        require_actual_ediff(outcar,1e-9,tags["EDIFF"])
        mesh=list(map(int,tree.findtext("kpoints/generation/v[@name='divisions']").split()))
        assert mesh==row["kmesh"]==unshifted_gamma_mesh((leaf/"KPOINTS").read_text())
        assert float(tags["ENMAX"])==inc["ENCUT"]==row["ENCUT_eV"]
        steps=tree.findall("calculation")
        assert len(steps)==row["ionic_steps"] and 1<=len(steps)<=(2 if relax else 1)
        assert all(0<len(step.findall("scstep"))<160 for step in steps)
        geometry_equal(read(leaf/"POSCAR",format="vasp"),previous)
        actual=read(leaf/"vasprun.xml",format="vasp-xml")
        next_geometry=read(leaf/"CONTCAR",format="vasp")
        geometry_equal(next_geometry,actual)
        if not relax:geometry_equal(actual,previous)
        raw=charge_and_result(leaf)
        assert raw["charge_e"]==0 and raw["NELECT"]==4
        force=float(np.linalg.norm(raw["forces_eV_A"],axis=1).max())
        stress=raw["stress_VASP_kbar"]*.1
        assert np.isfinite([force,raw["energy_eV"]]).all() and np.isfinite(stress).all()
        assert abs(force-row["max_force_eV_A"])<1e-7 and abs(raw["energy_eV"]-row["energy_eV"])<1e-7
        assert np.allclose(stress,row["stress_GPa"],atol=1e-7,rtol=0)
        result=dict(label=label,energy_eV=raw["energy_eV"],max_force_eV_A=force,
                    stress_GPa=stress.tolist(),max_stress_GPa=float(abs(stress).max()),kmesh=mesh,
                    ENCUT_eV=inc["ENCUT"],XML_sha256=sha(xml),CONTCAR_sha256=sha(cont))
        if label=="final_static":
            for name in ("INCAR","KPOINTS","POSCAR","CONTCAR","vasprun.xml"):
                (OUT/name).write_bytes((leaf/name).read_bytes())
        return result,next_geometry


def main():
    claim=json.loads((OUT/"claim.json").read_bytes())
    job=196945
    assert claim["worker_job"]==str(job) and claim["stage"]=="driver_finished" and claim["exit_code"]==0
    assert claim["task"]["id"]==CASE and claim["scientific_worker_status"]["stage"]=="closed_parent_requires_independent_raw_audit"
    package=ROOT/"deployment"/CASE
    manifest=(package/"manifest.json").read_bytes()
    assert sha(manifest)==claim["task"]["manifest_sha256"]
    cfg=json.loads(manifest)
    entry=cfg["materials"][0]
    prior=entry["geometry_only_restart_review"]
    assert sha((package/entry["POSCAR"]).read_bytes())==prior["restart_sha256"]
    receipt=claim["raw_archive"]
    file=OUT/"public_raw.zip"
    assert file.stat().st_size==receipt["bytes"] and sha(file.read_bytes())==receipt["sha256"]
    ledger=subprocess.check_output(["ssh","battery-server",
        "sacct -X -j 196945 -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList,End"],text=True).strip()
    assert ledger.startswith("196927_0|196945|NODE_FAIL|") and "|gpu01|" in ledger
    prefix=f"campaigns/{CASE}/LiH_rocksalt/job_{job}/"
    archive_package=f"deployment/{CASE}/"
    input_atoms=read(package/entry["POSCAR"],format="vasp")
    signature=[dict(atomspertype=1,element=s,valence=p["ZVAL"],pseudopotential=p["TITEL"])
               for s,p in zip(input_atoms.get_chemical_symbols(),entry["PAW_metadata"])]
    with zipfile.ZipFile(file) as z:
        names=z.namelist()
        assert len(names)==len(set(names)) and all(Path(n).name not in {"POTCAR","WAVECAR","CHG","CHGCAR"} for n in names)
        assert z.read(archive_package+"manifest.json")==manifest
        assert json.loads(z.read(prefix+"frozen_manifest.json"))==cfg
        for name,digest in cfg["files"].items():
            assert sha(z.read(archive_package+name))==digest==sha((package/name).read_bytes())
        assert z.read(prefix+"executed_driver.py")==z.read(archive_package+"run_crystal_cohort_level1_GPU_v1.py")
        assert z.read("deployment/gamma_priority_resume_GPU_20261117/worker.py")==(
            ROOT/"deployment/gamma_priority_resume_GPU_20261117/worker.py").read_bytes()
        assert json.loads(z.read(prefix+"paw_metadata.json"))==entry["PAW_metadata"]
        assert json.loads(z.read(prefix+"status.json"))==claim["scientific_worker_status"]
        worker=json.loads(z.read(prefix+"result.json"))
        rows=worker["points"]
        assert rows==json.loads(z.read(prefix+"partial_result.json"))["points"]
        assert [r["label"] for r in rows]==["cut650","cut750","cut850","cut950","kspacing_0.16",
            "relax_chunk_001","relax_chunk_002","final_static","final_cutoff_control","final_kpoint_control"]
        audited={}
        reference=input_atoms
        for r in rows:
            label=r["label"]
            result,next_geometry=observe(z,prefix,r,reference,cfg,signature,job)
            audited[label]=result
            if label.startswith("relax_chunk_"):
                assert result["max_force_eV_A"]<=.005 and result["max_stress_GPa"]<=.05
                reference=next_geometry
    pairs=[("cut850","cut950"),("cut950","kspacing_0.16")]
    checks=[static_difference(audited[a],audited[b],2) for a,b in pairs]
    assert checks==[worker["initial_cutoff_control"],worker["initial_kpoint_control"]]
    ref=audited["final_static"]
    assert ref["ENCUT_eV"]==950 and ref["max_force_eV_A"]<=.005 and ref["max_stress_GPa"]<=.05
    assert audited["final_cutoff_control"]["ENCUT_eV"]==1050
    assert audited["final_cutoff_control"]["kmesh"]==ref["kmesh"]
    assert audited["final_kpoint_control"]["ENCUT_eV"]==950
    assert all(a>b for a,b in zip(audited["final_kpoint_control"]["kmesh"],ref["kmesh"]))
    final_checks={k:static_difference(ref,audited[f"final_{k}_control"],2) for k in ("cutoff","kpoint")}
    assert final_checks==worker["final_controls"] and all(r["accepted"] for r in checks+list(final_checks.values()))
    report=dict(formula="LiH",job=job,scheduler=ledger,parent=ref,stages=list(audited.values()),
                initial_controls=checks,final_controls=final_checks,source_archive_sha256=receipt["sha256"],
                method="neutral scalar PBE; VASP e_0_energy for one LiH formula",
                accepted_as_bulk_reference=True,LiOH_reaction_energy_eV=None)
    (OUT/"audit.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(report["parent"])


if __name__=="__main__":
    main()

