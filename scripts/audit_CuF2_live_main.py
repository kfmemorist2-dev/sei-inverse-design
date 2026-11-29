"""Reconstruct CuF2 endpoint forces, stresses, and spin from raw VASP checkpoints."""

import hashlib
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def check(folder, row):
    path = folder / row["archive"]
    assert sha(path.read_bytes()) == row["sha256"]
    assert sha(Path(row["source_CIF"]).read_bytes()) == row["source_CIF_sha256"]
    with ZipFile(path) as bundle:
        cfg = json.loads(bundle.read("package_manifest.json"))
        task = json.loads(bundle.read("continuous_claim.json"))["task"]
        entry = cfg["materials"][task["index"]]
        assert entry["case"] == row["candidate"]
        assert sha(bundle.read("executed_driver.py")) == cfg["files"][task["driver"]]
        assert sha(bundle.read("frozen_input_POSCAR")) == cfg["files"][entry["POSCAR"]]
        reported = {v["label"]: v for v in json.loads(bundle.read("partial_result.json"))["points"]}
        checks = []
        previous = None
        for point in row.get("sampled_chunks", (row["first"], row["latest"])):
            label = point["chunk"]
            read = lambda name: bundle.read(f"{label}/{name}")
            xml, saved = read("vasprun.xml"), reported[label]
            assert sha(xml) == saved["XML_sha256"] and sha(read("CONTCAR")) == saved["CONTCAR_sha256"]
            chunk_number = int(label.rsplit("_", 1)[1])
            continuity_verified = previous is not None and previous[0] + 1 == chunk_number
            if continuity_verified:
                assert sha(read("POSCAR")) == previous[1]
            previous = (chunk_number, saved["CONTCAR_sha256"])
            require_normal_gpu_termination(read("OUTCAR"), read("vasp.stdout"))
            root = ET.fromstring(xml)
            atomic = root.findall("atominfo/array[@name='atoms']/set/rc/c[1]")
            symbols = [x.text.strip() for x in atomic]
            assert len(symbols) == entry["atoms"]
            require_same_paw(xml, [dict(element=m["species"], atomspertype=symbols.count(m["species"]),
                                       valence=m["ZVAL"], pseudopotential=m["TITEL"])
                                   for m in entry["PAW_metadata"]])
            param = lambda tag: root.findtext(f"parameters//i[@name='{tag}']")
            assert float(param("ENMAX")) == point["cutoff_eV"]
            assert float(param("NELECT")) == entry["NELECT"]
            assert int(param("ISPIN")) == 2
            assert list(map(int, root.findtext("kpoints/generation/v[@name='divisions']").split())) == point["kmesh"]
            frames = root.findall("calculation")
            record = frames[-1]
            counts = [len(frame.findall("scstep")) for frame in frames]
            assert all(0 < count < int(param("NELM")) for count in counts)
            force = max(math.sqrt(sum(float(x)**2 for x in v.text.split())) for v in record.findall("varray[@name='forces']/v"))
            stress = max(abs(float(x)) for v in record.findall("varray[@name='stress']/v") for x in v.text.split()) / 10
            energy = float(record.findtext("energy/i[@name='e_0_energy']"))
            assert math.isclose(force, point["force_eV_A"], abs_tol=1e-10, rel_tol=0)
            assert math.isclose(stress, point["stress_GPa"], abs_tol=1e-10, rel_tol=0)
            assert math.isclose(energy, point["energy_eV"], abs_tol=1e-8, rel_tol=0)
            moments = re.findall(rb"\bmag=\s*([+-]?\d+\.\d+)", read("OSZICAR"))
            assert len(moments) == len(frames)
            checks.append(dict(chunk=label, force_eV_A=force, stress_GPa=stress, energy_eV=energy,
                               electronic_steps=counts, XML_sha256=sha(xml),
                               cell_total_magnetic_moment_mu_B=float(moments[-1]),
                               previous_sample_CONTCAR_matches_POSCAR=continuity_verified))
    return dict(worker_job=row["worker_job"], archive_sha256=row["sha256"], candidate=row["candidate"],
                closed_relaxation_calls=row["closed_relaxation_calls"], audited=checks, parent_admitted=False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    folder = Path(sys.argv[1])
    rows = json.loads((folder / "CuF2_live_main_checkpoint.json").read_bytes())["workers"]
    output = json.dumps([check(folder, row) for row in rows], indent=2, allow_nan=False) + "\n"
    (folder / "CuF2_live_main_raw_audit_20261125.json").write_text(output, encoding="utf-8")
    print(output)
