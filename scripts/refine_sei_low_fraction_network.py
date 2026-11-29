"""Resolve low-volume ion channels and compare thickness and lateral transport."""
import hashlib
import json

import numpy as np
from scipy.ndimage import label

from compare_sei_3d import ROOT, conductivity
from homogenize_sei_voxels import homogenize
from optimize_sei_composites import stiffness, pareto

SOURCE = ROOT/"results/composite_3d_elastic_v1/integrated_screen.json"
TARGET = ROOT/"config/sei_inverse_targets_v1.json"
OUTPUT = ROOT/"results/sei_low_fraction_network_v3"


def geometries():
    z,y,x=np.indices((16,16,16))
    for width in range(1,6):
        # Four posts with defined open terminal contacts on a common lattice.
        posts = (x%8>=2)&(x%8<2+width)&(y%8>=2)&(y%8<2+width)
        yield f"posts_{width}", posts
        middle = z==8
        yield f"one_axis_bridge_{width}", posts | (middle & (y%8==2))
        yield f"two_axis_bridge_{width}", posts | (middle & ((y%8==2)|(x%8==2)))
        yield f"interrupted_posts_{width}", posts & ~middle


def evaluate(name, mask, literature, budget):
    low = literature["LiF"]["sigma_S_cm"]
    fraction = float(mask.mean())
    components,_ = label(mask)
    connected = bool(np.any(np.intersect1d(components[0],components[-1])>0))
    directions = {}
    films = []
    for phase in ("alpha_Li3N","beta_Li3N"):
        high = literature[phase]["sigma_S_cm"]
        upper = (1-fraction)*low+fraction*high
        lower = 1/((1-fraction)/low+fraction/high)
        sig = {d: conductivity(np.where(mask,high/low,1.),axis)*low
               for axis,d in enumerate(("z","y","x"))}
        assert all(lower*(1-1e-6)<=s<=upper*(1+1e-6) for s in sig.values())
        if name.startswith("posts_"):
            assert connected and np.isclose(sig["z"],upper,rtol=1e-7)
        if name.startswith("interrupted_"):
            assert not connected and sig["z"]<=16*low*(1+1e-6)
        directions[phase]=dict(sigma_xyz_S_cm=sig,through_ASR_ohm_cm2=8e-6/sig["z"],
            in_plane_ohm_per_square={k:1/(8e-6*sig[k]) for k in ("x","y")},
            relative_to_parallel_z=sig["z"]/upper)
        for outer in (1e-7,4e-7,1e-6,1e-5):
            for interfaces in (0.,2.,5.):
                total=8e-6/sig["z"]+2e-6/outer+interfaces
                films.append(dict(phase=phase,outer_sigma_S_cm=outer,contact_ASR=interfaces,
                                  ASR=total,pass_budget=total<=budget))
    nominal=max(r["ASR"] for r in films if r["outer_sigma_S_cm"]==4e-7 and r["contact_ASR"]==2)
    return dict(id=name,nitride_fraction=fraction,z_percolates=connected,
                contact_fraction_li=float(mask[0].mean()),contact_fraction_electrolyte=float(mask[-1].mean()),
                transport=directions,film_scenarios=films,nominal_worst_ASR=nominal,
                min_plane_sigma_over_polymorphs=min(r["sigma_xyz_S_cm"][d]
                                                   for r in directions.values() for d in ("x","y")))


def main():
    source=json.loads(SOURCE.read_bytes())
    settings=json.loads(TARGET.read_bytes())
    budget=settings["sei_polarization_budget_mV"]/settings["current_density_mA_cm2"]
    OUTPUT.mkdir(exist_ok=True)
    rows=[]
    masks=dict(geometries())
    for name,mask in masks.items():
        rows.append(evaluate(name,mask,source["literature"],budget))
        np.savez_compressed(OUTPUT/(name+".npz"),phase_index_zyx=mask.astype(np.uint8))
    feasible=[r for r in rows if r["z_percolates"] and r["nominal_worst_ASR"]<=budget]
    front=pareto(feasible,lambda r:(r["nitride_fraction"],r["nominal_worst_ASR"],
                                    -np.log10(r["min_plane_sigma_over_polymorphs"])))
    minimum=min(feasible,key=lambda r:(r["nitride_fraction"],r["nominal_worst_ASR"]))
    balanced=max((r for r in feasible if r["nitride_fraction"]<=.125),
                 key=lambda r:r["min_plane_sigma_over_polymorphs"])
    beta_path=ROOT/"results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json"
    beta=json.loads(beta_path.read_bytes())
    assert beta["raw_native_tensor_audit_passed"] and beta["tensor_comparison"]["accepted"]
    lif=source["mechanics_LiF_Li2S"]["phase_evidence"]["COD:9008667"]
    tensors=np.array([stiffness(p["B_GPa"],p["G_GPa"]) for p in (lif,beta["properties"])])
    for row in (minimum,balanced):
        c=homogenize(masks[row["id"]].astype(int),tensors)
        row["Cij_GPa"]=c.tolist()
        row["E_xyz_GPa"]=(1/np.diag(np.linalg.inv(c))[:3]).tolist()
    lookup={r["id"]:r for r in rows}
    assert lookup["two_axis_bridge_1"]["min_plane_sigma_over_polymorphs"] > 100*lookup["posts_1"]["min_plane_sigma_over_polymorphs"]
    report=dict(source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        beta_elastic_audit_sha256=hashlib.sha256(beta_path.read_bytes()).hexdigest(),literature=source["literature"],
        mesh_zyx=[16]*3,axis_scope="z through thickness; x/y in-plane",inner_nm=80,outer_nm=20,
        budget_ASR=budget,film_scenario_count=sum(len(r["film_scenarios"]) for r in rows),
        minimum_tested_feasible=minimum["id"], strongest_worst_plane_below_12p5=balanced["id"],
        pareto_ids=[r["id"] for r in front],architectures=rows,
        caveats=["literature-conditioned scalar transport", "assumed outer and contact terms",
                 "perfect-bond ideal beta elasticity", "no verified synthesis or damage/leakage ranking"])
    (OUTPUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    for r in (minimum,balanced,lookup["interrupted_posts_1"]):
        print(r["id"],r["nitride_fraction"],r["nominal_worst_ASR"],
              r["min_plane_sigma_over_polymorphs"],r.get("E_xyz_GPa"))


if __name__=="__main__":
    main()
