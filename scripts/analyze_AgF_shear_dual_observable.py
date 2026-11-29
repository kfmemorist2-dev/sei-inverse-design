"""Recompute directional AgF shear from both raw energy and work-conjugate stress."""
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from pymatgen.io.ase import AseAtomsAdaptor
from scipy.constants import electron_volt

from audit_AgF_PBE_shear_20261115 import ROOT, replay, sha, static_geometry
from crystal_property_ingest import encode

sys.path.insert(0,str(ROOT))
from sei import cauchy_to_second_piola


DEST = ROOT/"results/AgF_PBE_shear_raw_20261115"
OUT = DEST/"energy_stress_crosscheck.json"
CASE = "AgF_PBE_shear_controls_GPU_v1"
PHASE = "COD:9008598"
CALC = "DFT_DERIVED:AgF:PBE:directional_xy_shear:array195895"


def analyze():
    old = (DEST/"raw_audit.json").read_bytes()
    report = replay()
    if report != json.loads(old):
        raise ValueError("The 11-point replay differs from the retained original")
    grouped = {}
    inputs = []
    for item in report["raw_calls"]:
        spec = item["entry"]
        job = item["source_job"]
        work = f"campaigns/{CASE}/{spec['case']}/job_{job}/static/vasprun.xml"
        with zipfile.ZipFile(DEST/f"job{job}.zip") as raw:
            xml = raw.read(work)
        assert sha(xml) == item["XML_sha256"]
        tree = ET.fromstring(xml)
        state = tree.find("calculation")
        stress = -.1*np.array([np.fromstring(v.text,sep=" ") for v in state.findall("varray[@name='stress']/v")])
        forces = np.array([np.fromstring(v.text,sep=" ") for v in state.findall("varray[@name='forces']/v")])
        assert stress.shape==(3,3) and forces.shape==(2,3) and np.isfinite(stress).all() and np.isfinite(forces).all()
        f = np.array(spec["deformation_gradient"])
        green = (f.T@f-np.eye(3))/2
        amplitude = spec["amplitude"]
        chosen = np.zeros((3,3))
        chosen[0,1] = chosen[1,0] = amplitude/2
        assert np.allclose(green,chosen,atol=1e-12,rtol=0)
        force = float(np.linalg.norm(forces,axis=1).max())
        assert force <= .005
        piola = cauchy_to_second_piola(stress,f)
        assert np.allclose(piola,piola.T,atol=1e-7,rtol=0)
        structure = AseAtomsAdaptor.get_structure(static_geometry(tree))
        value = dict(**item,PK2_xy_GPa=float(piola[0,1]),max_force_eV_A=force,structure=structure.as_dict())
        grouped[spec["group"],amplitude] = value
        inputs.append(value)
    compared=[]
    for value in report["curvatures"]:
        group, amp = value["group"], value["amplitude"]
        neg, center, pos = (grouped[group,a] for a in (-amp,0.,amp))
        from_energy = value["energy_curvature_eV"]*electron_volt*1e21/center["volume_A3"]
        from_stress = (pos["PK2_xy_GPa"]-neg["PK2_xy_GPa"])/(2*amp)
        assert max(from_energy,from_stress)<0
        compared.append(dict(group=group,amplitude=amp,energy_curvature_per_volume_GPa=from_energy,
                             PK2_central_slope_GPa=from_stress,
                             stress_minus_energy_GPa=from_stress-from_energy,
                             actual_source_jobs=[r["source_job"] for r in (neg,center,pos)]))
    return dict(original_audit_sha256=sha(old),actual_calls=inputs,comparisons=compared,
                both_observables_negative_at_all_tested_settings=True,
                scope="Specific two-atom neutral AgF PBE parent and affine xy shear. "
                      "The energy curvature is normalized by the undeformed cell volume. "
                      "The original cell may have residual hydrostatic stress.",
                full_elastic_tensor_admitted=False,stable_phase_admitted=False,
                HSE_mechanics_inferred=False,fracture_or_absolute_conductivity_admitted=False)


def ingest_agf_shear(connection,root):
    result = analyze()
    OUT.write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    source = OUT.relative_to(root).as_posix()
    phase = connection.execute("SELECT formula FROM single_phase WHERE id=?",(PHASE,)).fetchone()
    if phase!=("AgF",):
        raise ValueError("AgF phase record is missing")
    method = dict(XC="PBE",charge_e=0,NELECT=18,comparison=["free energy curvature","second Piola-Kirchhoff stress slope"],
                  strain="engineering xy shear from Green-Lagrange tensor")
    scope = dict(phase="AgF",fixed_affine_directional_probe=True,full_elastic_tensor_admitted=False,
                 stable_phase_admitted=False,multiobjective_ranking_admitted=False)
    provenance = dict(base_raw_audit_sha256=result["original_audit_sha256"],
                      source_jobs=[p["source_job"] for p in result["actual_calls"]],
                      analyzer_sha256=sha(Path(__file__).read_bytes()))
    connection.execute("""INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,
                        model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)""",
                       (CALC,PHASE,"directional_shear_energy_stress_diagnostic",encode(method),encode(scope),
                        source,sha(OUT.read_bytes()),encode(provenance)))
    geometries={}
    for point in result["actual_calls"]:
        job=point["source_job"]
        geometry=CALC+":"+str(job)
        geometries[job]=geometry
        connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                           (geometry,CALC,"fixed_affine_shear_geometry",point["XML_sha256"],encode(point["structure"])))
    observations=0
    for row in result["comparisons"]:
        group, amp = row["group"], row["amplitude"]
        center=geometries[row["actual_source_jobs"][1]]
        for key in ("energy_curvature_per_volume_GPa","PK2_central_slope_GPa"):
            name=CALC+f":{group}:{amp}:{key}"
            connection.execute("INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
                (name,CALC,center,"AgF_xy_"+key,encode(row[key]),"GPa",
                 "directional_fixed_affine_negative_shear_diagnostic_only",encode(row),0))
            observations+=1
    return [dict(calculation_id=CALC,phase="AgF",observations=observations,source_audit=source)]


if __name__ == "__main__":
    result=analyze()
    OUT.write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(result["comparisons"]))
