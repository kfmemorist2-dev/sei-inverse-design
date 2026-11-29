"""Freeze independent AgF shear energy/stress probes for the original PBE parent."""
import hashlib
import json
import shutil
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar, Kpoints, Poscar

from neb_raw_identity_contract import paw_signature

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from finite_strain_DFT_contract import states

CASE = "AgF_PBE_shear_controls_GPU_v1"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    source = ROOT / "results/server_bundles/AgF_20261106T034130Z.zip"
    prefix = "campaigns/bulk_pilot_v1/AgF/"
    with zipfile.ZipFile(source) as z:
        parent_raw = z.read(prefix + "relax/CONTCAR")
        parent_xml = z.read(prefix + "relax/vasprun.xml")
        base_incar = Incar.from_str(z.read(prefix + "elastic/INCAR").decode())
        raw_k = Kpoints.from_str(z.read(prefix + "relax/KPOINTS").decode())
        old_paw = json.loads(z.read(prefix + "paw_metadata.json"))
        old_C44 = []
        for label in ("elastic", "elastic_halfstep"):
            leaf = prefix + label + "/"
            if z.read(leaf + "POSCAR") != parent_raw:
                raise ValueError("Native shear source is not the original relaxed parent")
            raw = z.read(leaf + "OUTCAR").decode(errors="replace")
            if "General timing and accounting" not in raw:
                raise ValueError("Original native OUTCAR does not show normal termination")
            tail = raw.rsplit("TOTAL ELASTIC MODULI (kBar)", 1)[1]
            xy = next(line.split() for line in tail.splitlines() if line.strip().startswith("XY "))
            old_C44.append(float(xy[4]) * .1)
    original = ET.fromstring(parent_xml)
    if float(original.find("parameters//i[@name='NELECT']").text) != 18:
        raise ValueError("Wrong archived AgF charge state")
    signature = paw_signature(parent_xml)
    parent = Structure.from_str(parent_raw.decode(), fmt="poscar")
    if [site.specie.symbol for site in parent] != ["Ag", "F"] or not all(v < 0 for v in old_C44):
        raise ValueError("Expected original two-atom AgF with negative native shear")
    if raw_k.kpts != [(33, 33, 33)] or base_incar["ENCUT"] != 950:
        raise ValueError("Reference numerical settings differ")
    inventory = json.loads((ROOT / "results/crystal_catalog_PAW/job_195813/report.json").read_bytes())
    datasets = {r["species"]: r for r in inventory["PAW_metadata"]}
    selected = [datasets[s] for s in ("Ag", "F")]
    if [p["sha256"] for p in selected] != [p["sha256"] for p in old_paw]:
        raise ValueError("PAW inventory and archived parent disagree")
    (directory := ROOT / "deployment" / CASE).mkdir()
    (directory / "parent_CONTCAR").write_bytes(parent_raw)
    (directory / "parent_vasprun.xml").write_bytes(parent_xml)
    rows = []
    settings = [("reference", 950, 33), ("cutoff", 1050, 33), ("mesh", 950, 39)]
    for group, cut, mesh in settings:
        shears = [(0., np.eye(3))]
        shears.extend((state["sign"] * state["magnitude"], np.asarray(state["deformation_gradient"]))
                      for state in states() if state["component"] == 5
                      and (group == "reference" or state["magnitude"] == .01))
        for index, (amplitude, deformation) in enumerate(shears):
            case = f"{group}_{index}"
            work = directory / case
            work.mkdir()
            strained = Structure(parent.lattice.matrix @ deformation.T, parent.species, parent.frac_coords)
            (work / "POSCAR").write_bytes(Poscar(strained).get_str().encode())
            incar = Incar(dict(base_incar))
            del incar["NFREE"]
            incar.update(EDIFF=1e-8, ENCUT=cut, IBRION=-1, NSW=0, ISIF=2, NELECT=18, NELM=220,
                         KPAR=1, NCORE=1)
            (work / "INCAR").write_bytes((str(incar) + "\n").encode())
            (work / "KPOINTS").write_bytes(str(Kpoints.gamma_automatic([mesh] * 3)).encode())
            rows.append(dict(case=case, material_id="COD:9008598", POSCAR=case + "/POSCAR",
                             group=group, ENCUT_eV=cut, mesh=[mesh] * 3, amplitude=amplitude,
                             deformation_gradient=deformation.tolist()))
    for name in ("run_bulk_pilot.py", "normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                 "neb_raw_identity_contract.py", "run_AgF_PBE_shear_controls_GPU_v1.py"):
        source_dir = ROOT / ("deployment/crystal_cohort_level1_GPU_wave5_v1" if name == "run_bulk_pilot.py" else "scripts")
        shutil.copy2(source_dir / name, directory / name)
    config = dict(case=CASE, materials=rows, source_archive=source.relative_to(ROOT).as_posix(),
                  source_archive_sha256=sha(source.read_bytes()), parent_CONTCAR_sha256=sha(parent_raw),
                  parent_vasprun_sha256=sha(parent_xml), original_native_C44_GPa=old_C44,
                  expected_PAW_signature=signature, PAW_metadata=selected, PAW_archive=inventory["source_archive"],
                  required_GPU_binary_sha256="78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698",
                  elastic_properties_admitted=False, method_scope="PBE fixed affine cells, checked ionic stationarity; signed shear diagnostic.",
                  files={p.relative_to(directory).as_posix(): sha(p.read_bytes()) for p in sorted(directory.rglob("*")) if p.is_file()})
    (directory / "manifest.json").write_bytes((json.dumps(config, indent=2) + "\n").encode())
    print(json.dumps(dict(cases=len(rows), source_C44_GPa=old_C44, sha256=sha((directory / "manifest.json").read_bytes()))))


if __name__ == "__main__":
    main()
