"""Freeze audited beta-Li3N endpoints and the intended periodic IDPP seed."""
import hashlib
import io
import json
import shutil
import zipfile
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read, write
from ase.mep import NEB

ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_Li3N_class0_NEB_GPU_v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pair_path = ROOT / "results/beta_Li3N_class0_endpoint_pair_raw_audit_20261110.json"
    pair = json.loads(pair_path.read_bytes())
    original_path = ROOT / "deployment/polymorph_vacancy_endpoints_v1/manifest.json"
    original = next(r for r in json.loads(original_path.read_bytes())["cases"]
                    if r["case"] == "beta_Li3N_ideal_class0")
    path = ROOT / "deployment" / CASE
    path.mkdir()
    endpoint_dir = path / "endpoints"
    metadata = dict(phase="beta_Li3N_ideal", charge_e=-1, NELECT=110, atoms=31,
                    kmesh=[7, 7, 7], ENCUT_eV=1050, EDIFF_eV=1e-9)
    endpoints = {}
    frames = []
    for label, evidence in zip(("initial", "final"), pair["endpoint_evidence"]):
        audit_path = ROOT / evidence["audit"]
        proof = json.loads(audit_path.read_bytes())
        raw = audit_path.parent / (label + "_raw.zip")
        if sha(audit_path) != evidence["audit_sha256"] or sha(raw) != proof["raw_archive_sha256"]:
            raise ValueError("Endpoint audit or raw output changed")
        if not proof["endpoint_accepted"] or proof["max_force_eV_A"] > .0005:
            raise ValueError("Endpoint force gate fails")
        folder = endpoint_dir / label
        folder.mkdir(parents=True)
        with zipfile.ZipFile(raw) as z:
            for name in ("vasprun.xml", "CONTCAR", "POSCAR", "INCAR", "KPOINTS"):
                (folder / name).write_bytes(z.read(name))
        if sha(folder / "vasprun.xml") != proof["XML_sha256"]:
            raise ValueError("Endpoint XML changed")
        frames.append(read(folder / "vasprun.xml", format="vasp-xml"))
        endpoints[label] = dict(XML_sha256=proof["XML_sha256"], CONTCAR_sha256=sha(folder / "CONTCAR"),
                                source_audit=evidence, actual_PAW_sha256=proof["actual_PAW_sha256"])
    if len({r["actual_PAW_sha256"] for r in endpoints.values()}) != 1:
        raise ValueError("Endpoint PAWs differ")
    initial, final = frames
    moving = original["moving_Li_index_after_vacancy"]
    if initial.get_chemical_symbols() != final.get_chemical_symbols() or not np.allclose(initial.cell, final.cell, rtol=0, atol=1e-8):
        raise ValueError("Endpoints change species order or fixed cell")
    vectors, distances = find_mic(final.positions - initial.positions, initial.cell, pbc=True)
    directed = np.asarray(original["moving_Li_displacement_A"])
    if (moving != int(distances.argmax()) or initial[moving].symbol != "Li"
        or np.linalg.norm(vectors[moving] - directed) > .5
        or np.max(np.delete(distances, moving)) > .7):
        raise ValueError("Relaxed path differs from intended moving Li and periodic branch")
    images = [initial.copy() for _ in range(6)] + [final.copy()]
    neb = NEB(images, method="improvedtangent", parallel=False)
    neb.interpolate(mic=True, method="idpp")
    displacements = np.asarray([find_mic(b.positions-a.positions, initial.cell, pbc=True)[0]
                                for a, b in zip(images, images[1:])])
    if not np.allclose(displacements.sum(axis=0), vectors, rtol=0, atol=1e-6):
        raise ValueError("Seed path changed periodic winding")
    minima = []
    for atoms in images:
        d = atoms.get_all_distances(mic=True)
        np.fill_diagonal(d, np.inf)
        minima.append(float(d.min()))
    if min(minima) < 1.2:
        raise ValueError("IDPP seed contains an atomic overlap")
    write(path / "initial_images.traj", images)
    report = dict(ready_for_pilot_NEB=True, metadata=metadata, endpoints=endpoints,
                  original_polymorph_manifest_sha256=sha(original_path), endpoint_pair_audit_sha256=sha(pair_path),
                  moving_atom=moving, moving_Li_MIC_displacement_A=vectors[moving].tolist(),
                  total_IDPP_displacement_A=displacements[:, moving].sum(axis=0).tolist(),
                  min_pair_distance_A=minima, endpoint_Hessian_verified=False,
                  endpoint_energy_difference_eV=pair["final_minus_initial_eV"])
    (path / "audit.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    previous = ROOT / "deployment/phosphate_class0_NEB_GPU_cold_start_v3"
    for name in ("run_bulk_pilot.py", "neb_raw_identity_contract.py", "validate_interface_snapshot.py"):
        shutil.copy2(previous / name, path / name)
    runner = previous.joinpath("run.py").read_text()
    runner = runner.replace("Li3PO4_class0_VLi_minus1", "beta_Li3N_ideal_class0_VLi_minus1")
    runner = runner.replace("charged_NEB_phosphate_cold_start_v3", "charged_NEB_beta_Li3N_class0_v1")
    start = runner.index("    source=")
    stop = runner.index("    audit=json.loads", start)
    runner = runner[:start] + """    package=Path(__file__).resolve().parent
    source=package
    execution=json.loads((package/'manifest.json').read_bytes())
    for name,digest in execution['files'].items():
        if sha(package/name)!=digest:raise ValueError('Execution package differs')
""" + runner[stop:]
    runner = runner.replace("folder=source/label", "folder=source/'endpoints'/label").replace(">.025", ">.0005")
    runner = runner.replace("80*1024**3", "24*1024**3").replace(",reference_endpoint_MaxRSS_KiB=61422536", "")
    runner = runner.replace("        # Endpoint127atom/606e actualMaxRSS58.6GiB; reserve110GiB with at least80GiB actually available on a128GiB node.\n", "")
    runner = runner.replace("        paw=ROOT/'campaigns/bulk_pilot_v1'/meta['phase']/'POTCAR'\n", "")
    runner = runner.replace("species={'LiF':['Li_sv','F'],'Li3N':['Li_sv','N'],'Li3PO4':['Li_sv','P','O']}[meta['phase']]", "species=['Li_sv','N']")
    runner = runner.replace("if b''.join(blocks)!=paw.read_bytes():", "if hashlib.sha256(b''.join(blocks)).hexdigest()!=audit['endpoints']['initial']['actual_PAW_sha256']:")
    runner = runner.replace("pawhash=sha(paw)", "pawhash=hashlib.sha256(b''.join(blocks)).hexdigest()")
    runner = runner.replace("EDIFF_eV=1e-7", "EDIFF_eV=meta['EDIFF_eV']").replace("ediff=1e-7", "ediff=meta['EDIFF_eV']").replace("nelm=180","nelm=240")
    runner = runner.replace("        initial,final=endpoints;images=[initial]+[initial.copy() for _ in range(5)]+[final]\n", "        seed=read(package/'initial_images.traj',index=':')\n        images=[endpoints[0],*seed[1:-1],endpoints[1]]\n")
    runner = runner.replace("        neb.interpolate(mic=True,method='idpp' if args.case=='beta_Li3N_ideal_class0_VLi_minus1' else 'linear')\n", "")
    runner = runner.replace("        result=dict(case=args.case,energies_eV=energies,force_converged=bool(ok),", """        interior_saddle=max(energies[1:-1])>max(energies[0],energies[-1])
        barrier_candidate=ok and interior_saddle
        result=dict(case=args.case,energies_eV=energies,force_converged=bool(ok),
            interior_saddle_candidate=bool(interior_saddle),requires_independent_raw_audit=True,""")
    runner = runner.replace("if ok else None", "if barrier_candidate else None")
    compile(runner, "run.py", "exec")
    (path / "run.py").write_bytes(runner.encode())
    cfg = dict(binary_sha256="78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698",
               files={p.relative_to(path).as_posix(): sha(p) for p in sorted(path.rglob("*")) if p.is_file()})
    (path / "manifest.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    print(json.dumps(dict(package=CASE, sha256=sha(path / "manifest.json"), minima=minima)))


if __name__ == "__main__":
    main()
