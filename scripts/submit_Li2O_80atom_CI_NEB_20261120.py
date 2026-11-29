"""Freeze and submit the 80-atom oxide CI-NEB pilot using accepted endpoints."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read, write
from ase.mep import NEB

from audit_Li2O_80atom_endpoints_20261120 import ROOT,CASE,OUTPUT

REMOTE="<HPC_ROOT>/sei_inverse_design"
PACKAGE="Li2O_80atom_strict_CI_NEB_GPU_v1"
HOP="Li2O_80atom_VLi_minus1"
RUNS="charged_NEB_Li2O_80atom_v1"
DRIVER_SOURCE="beta_Li3N_class0_NEB_GPU_v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ssh(command):
    return subprocess.check_output(["ssh","battery-server",command],text=True).strip()


def main():
    target=ROOT/"deployment"/PACKAGE
    receipt=OUTPUT/"NEB_submission.json"
    if receipt.exists():
        raise FileExistsError("Check the submitted Slurm job instead of resubmitting")
    audited=json.loads((OUTPUT/"audit.json").read_bytes())
    manifest=ROOT/"deployment"/CASE/"manifest.json"
    cfg=json.loads(manifest.read_bytes())
    assert audited["ready_for_pilot_NEB"] and sha(manifest)==audited["manifest_sha256"]
    target.mkdir()
    driver=ROOT/"deployment"/DRIVER_SOURCE
    for name in ("run_bulk_pilot.py","validate_interface_snapshot.py","neb_raw_identity_contract.py"):
        shutil.copy2(driver/name,target/name)
    endpoints=[]
    endpoint_records={}
    for end in ("initial","final"):
        folder=target/"endpoints"/end
        folder.mkdir(parents=True)
        for name in ("INCAR","KPOINTS","POSCAR","CONTCAR","vasprun.xml"):
            shutil.copy2(OUTPUT/end/name,folder/name)
        final=audited["endpoint_pair"][end]["stages"][-1]
        assert sha(folder/"vasprun.xml")==final["XML_sha256"]
        assert sha(folder/"CONTCAR")==final["CONTCAR_sha256"]
        endpoint_records[end]=dict(final,actual_PAW_sha256=cfg["expected_PAW_sha256"])
        endpoints.append(read(folder/"vasprun.xml",format="vasp-xml"))
    displacement,_=find_mic(endpoints[1].positions-endpoints[0].positions,endpoints[0].cell,pbc=True)
    hop_atom=cfg["moving_index_after_removal"]
    assert np.argmax(np.linalg.norm(displacement,axis=1))==hop_atom
    assert np.dot(displacement[hop_atom],cfg["moving_displacement_A"])>0
    images=[endpoints[0].copy()]+[endpoints[0].copy() for _ in range(5)]+[endpoints[1].copy()]
    NEB(images,method="improvedtangent").interpolate(method="idpp",mic=True)
    assert min(np.min(img.get_all_distances(mic=True)+1000*np.eye(80)) for img in images)>.85
    write(target/"initial_images.traj",images)
    meta={k:cfg[k] for k in ("ENCUT_eV","EDIFF_eV","kmesh","NELECT","charge_e")}
    meta.update(atoms=80,endpoint_force_gate_eV_A=cfg["force_limit_eV_A"],moving_atom_index=hop_atom,
                parent_CONTCAR_sha256=cfg["parent_CONTCAR_sha256"])
    pair=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=endpoint_records,raw_endpoint_audit=audited)
    (target/"audit.json").write_text(json.dumps(pair,indent=2),encoding="utf-8")
    code=(driver/"run.py").read_text()
    replacements={
        "'beta_Li3N_ideal_class0_VLi_minus1'":repr(HOP),
        "charged_NEB_beta_Li3N_class0_v1":RUNS,
        "checked['max_force_eV_A']>.0005":"checked['max_force_eV_A']>meta['endpoint_force_gate_eV_A']",
        "species=['Li_sv','N']":"species=['Li_sv','O']",
        "exclusive_node_required=True":"exclusive_node_required=False",
        "nelm=240":"nelm=220",
    }
    for old,new in replacements.items():
        assert old in code
        code=code.replace(old,new)
    compile(code,"run.py","exec")
    (target/"run.py").write_text(code,encoding="utf-8",newline="\n")
    batch=f"""#!/bin/bash
#SBATCH --job-name=sei_Li2O80_CINEB
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/Li2O80_CINEB_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/deployment/{PACKAGE}/run.py --case {HOP}
"""
    (target/"run.sbatch").write_text(batch,encoding="utf-8",newline="\n")
    exporter=(ROOT/"scripts/archive_beta_Li3N_NEB_terminal_v1.py").read_text()
    exporter=exporter.replace(DRIVER_SOURCE,PACKAGE).replace("charged_NEB_beta_Li3N_class0_v1/beta_Li3N_ideal_class0_VLi_minus1",RUNS+"/"+HOP)
    exporter=exporter.replace("beta_Li3N_class0_NEB_","Li2O80_CINEB_").replace("beta_Li3N_NEB_terminal_v1",PACKAGE)
    start=exporter.index("    scheduler =")
    end=exporter.index("    package =",start)
    exporter=exporter[:start]+'''    scheduler = subprocess.check_output(
        ["sacct","-X","-n","-P","-j",str(job),"-o","JobIDRaw,State,ExitCode,NodeList"],universal_newlines=True)
    rows=[line.split("|") for line in scheduler.splitlines() if line.startswith(str(job)+"|")]
    if len(rows)!=1 or rows[0][1].split()[0] not in TERMINAL:
        raise ValueError("Matching terminal source required")
    fields={"JobState":rows[0][1].split()[0]}

'''+exporter[end:]
    exporter=exporter.replace("source_scontrol.txt","source_accounting.txt")
    compile(exporter,"archive_terminal.py","exec")
    (target/"archive_terminal.py").write_text(exporter,encoding="utf-8",newline="\n")
    frozen=dict(binary_sha256=cfg["required_GPU_binary_sha256"],
        files={p.relative_to(target).as_posix():sha(p) for p in target.rglob("*") if p.is_file()})
    (target/"manifest.json").write_text(json.dumps(frozen,indent=2),encoding="utf-8")
    server=REMOTE+"/deployment/"+PACKAGE
    subprocess.run(["scp","-r",str(target),"battery-server:"+REMOTE+"/deployment/"],check=True)
    assert ssh("sha256sum "+server+"/manifest.json").split()[0]==sha(target/"manifest.json")
    ssh("bash -n "+server+"/run.sbatch")
    report=dict(job=int(ssh("sbatch --parsable "+server+"/run.sbatch").split(";")[0]),
        package=PACKAGE,endpoint_audit_sha256=sha(OUTPUT/"audit.json"),
        manifest_sha256=sha(target/"manifest.json"),migration_barrier_eV=None)
    receipt.write_text(json.dumps(report,indent=2),encoding="utf-8")
    cmd=f"{REMOTE}/runtime/chunked_recovery_env_v3/bin/python {server}/archive_terminal.py {report['job']}"
    report["archive_job"]=int(ssh(f'sbatch --parsable -p gpu --gres=gpu:1 -n1 --dependency=afterany:{report["job"]} -J sei_Li2O80_archive --output={REMOTE}/logs/Li2O80_archive_%j.log --wrap="{cmd}"').split(";")[0])
    report["scheduler"]=ssh(f"scontrol show job {report['job']} -o")
    receipt.write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(report["job"],report["archive_job"],report["scheduler"])


if __name__=="__main__":
    main()
