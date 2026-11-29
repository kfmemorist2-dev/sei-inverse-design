"""Compare the evaluated local coordination at the persistent high-force site."""

import json
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from pymatgen.core import Structure

from audit_Ag2S_polymorph_relaxation_20261121 import matrix, sha
from audit_live_alumina_197052 import MATERIAL, OUT, ROOT


def observations(xml, contcar, record):
    if sha(xml) != record["XML_sha256"] or sha(contcar) != record["CONTCAR_sha256"]:
        raise ValueError("Raw output identity differs from the restart audit")
    last = ET.fromstring(xml).findall("calculation")[-1]
    frame = last.find("structure")
    atom_order = [site.specie for site in Structure.from_str(contcar.decode(), fmt="poscar")]
    geometry = Structure(matrix(frame.find("crystal"), "basis"), atom_order, matrix(frame, "positions"))
    forces = matrix(last, "forces")
    index = record["force_atom_index_zero_based"]
    assert geometry[index].specie.symbol == "O"
    assert np.allclose(forces[index], record["force_vector_eV_A"], atol=1e-12, rtol=0)
    force = forces[index]
    direction = force / np.linalg.norm(force)
    neighbors = sorted((site for site in geometry.get_neighbors(geometry[index], 4.0)
                        if site.specie.symbol == "Al"), key=lambda site: site.nn_distance)
    if len(neighbors) < 4:
        raise ValueError("Expected at least four nearby periodic aluminium partners")
    return dict(label=record["label"], site=index, force_eV_A=force.tolist(),
                nearest_four_periodic_Al_images=[
                    dict(index=int(neighbor.index), image=[int(i) for i in neighbor.image],
                         distance_A=float(neighbor.nn_distance),
                         cosine_force_to_neighbor=float(direction @
                             (neighbor.coords - geometry[index].coords) / neighbor.nn_distance))
                    for neighbor in neighbors[:4]
                ])


def main():
    source = OUT / "restart_boundary_comparison.json"
    report = json.loads(source.read_bytes())
    current = OUT / "selected_closed_calls.zip"
    if sha(current.read_bytes()) != report["raw_restart_archive_sha256"]:
        raise ValueError("Selected raw archive identity differs")
    origin = ROOT / "results/node_fail_recovery_20261118/196902" / MATERIAL
    first, *later = report["observations"]
    rows = [observations((origin / "vasprun.xml").read_bytes(), (origin / "CONTCAR").read_bytes(), first)]
    with ZipFile(current) as raw:
        for point in later:
            prefix = point["label"] + "/"
            rows.append(observations(raw.read(prefix + "vasprun.xml"), raw.read(prefix + "CONTCAR"), point))
    v1, v2 = (np.array(x["force_eV_A"]) for x in (rows[1], rows[-1]))
    angle = np.degrees(np.arccos(np.clip(v1@v2 / (np.linalg.norm(v1)*np.linalg.norm(v2)), -1., 1.)))
    output = dict(scope="Evaluated ionic geometries, periodic Al partner images and force direction; "
                        "no decomposition of forces into bonds or inference of reaction mechanisms.",
                  restart_boundary_audit_sha256=sha(source.read_bytes()), frames=rows,
                  first_to_last_restarted_force_direction_degrees=float(angle))
    (OUT / "evaluated_site_coordination.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(float(angle), [(x["label"], [round(n["distance_A"], 5) for n in x["nearest_four_periodic_Al_images"]])
                         for x in rows])


if __name__ == "__main__":
    main()
