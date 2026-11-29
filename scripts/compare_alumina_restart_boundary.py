"""Trace the largest force across the archived alumina restart boundary."""

import json
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from pymatgen.core import Structure

from audit_Ag2S_polymorph_relaxation_20261121 import matrix, sha
from audit_live_alumina_197052 import JOB, MATERIAL, OUT, PACKAGE, ROOT
from neb_raw_identity_contract import require_normal_gpu_termination


def witness(xml, contcar, point):
    if (sha(xml), sha(contcar)) != (point["XML_sha256"], point["CONTCAR_sha256"]):
        raise ValueError("Raw endpoint differs from its point record")
    tree = ET.fromstring(xml)
    calculations = tree.findall("calculation")
    forces = matrix(calculations[-1], "forces")
    geom = Structure.from_str(contcar.decode(), fmt="poscar")
    size = np.linalg.norm(forces, axis=1)
    atom = int(size.argmax())
    assert len(geom) == len(forces) and np.isclose(size[atom], point["max_force_eV_A"], atol=1e-12, rtol=0)
    assert len(calculations) == point["ionic_steps"]
    volume = geom.volume
    return dict(label=point["label"], Fmax_eV_A=float(size[atom]), force_atom_index_zero_based=atom,
                force_atom_element=geom[atom].specie.symbol, force_vector_eV_A=forces[atom].tolist(),
                stress_peak_GPa=float(np.abs(matrix(calculations[-1], "stress")).max()*.1),
                cell_volume_A3=volume, energy_eV=float(calculations[-1].findtext("energy/i[@name='e_0_energy']")),
                XML_sha256=sha(xml), CONTCAR_sha256=sha(contcar))


def main():
    previous = ROOT / "results/node_fail_recovery_20261118/196902" / MATERIAL
    cfg_path = ROOT / "deployment" / PACKAGE / "manifest.json"
    cfg = json.loads(cfg_path.read_bytes())
    entry, = [row for row in cfg["materials"] if row["case"] == MATERIAL]
    origin = entry["node_fail_source"]
    prior = json.loads((previous / "partial_result.json").read_bytes())["points"][-1]
    assert origin["source_job"] == 196902 and origin["restart_stage"] == prior["label"]
    assert origin["XML_sha256"] == prior["XML_sha256"] and origin["seed_sha256"] == prior["CONTCAR_sha256"]
    require_normal_gpu_termination((previous / "OUTCAR").read_bytes(), (previous / "vasp.stdout").read_bytes())
    seed = (previous / "CONTCAR").read_bytes()
    first = witness((previous / "vasprun.xml").read_bytes(), seed, prior)
    archive = OUT / "selected_closed_calls.zip"
    audit = json.loads((OUT / "analysis.json").read_bytes())
    assert audit["raw_checkpoint_sha256"] == sha(archive.read_bytes()) and audit["job"] == JOB
    with ZipFile(archive) as raw:
        assert seed == raw.read("relax_chunk_001/POSCAR")
        points = {row["label"]: row for row in json.loads(raw.read("partial_result.json"))["points"]}
        track = [first]
        for item in audit["samples"]:
            name = item["label"]
            track.append(witness(raw.read(name + "/vasprun.xml"), raw.read(name + "/CONTCAR"), points[name]))
    report = dict(
        scope="Closed VASP relaxation outputs across a geometry-only restart. Forces refer to the last evaluated "
              "ionic step of each call. A stored CONTCAR can be a subsequent optimizer step.",
        original_job=origin["source_job"], restart_job=JOB, restart_seed_sha256=sha(seed),
        raw_restart_archive_sha256=sha(archive.read_bytes()), observations=track,
        restart_boundary_force_jump_eV_A=track[1]["Fmax_eV_A"]-track[0]["Fmax_eV_A"],
        late_force_change_from_first_restarted_call_eV_A=track[-1]["Fmax_eV_A"]-track[1]["Fmax_eV_A"],
        any_sample_below_force_gate=any(row["Fmax_eV_A"] <= cfg["force_gate_eV_A"] for row in track),
        phase_admitted=False,
    )
    (OUT / "restart_boundary_comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print([(r["label"], r["Fmax_eV_A"], r["force_atom_index_zero_based"], r["force_atom_element"]) for r in track])


if __name__ == "__main__":
    main()
