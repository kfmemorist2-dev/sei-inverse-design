"""Evaluate contact resistance and equal-composition connectivity defects."""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from compare_sei_3d import ROOT, conductivity

BASE = ROOT/"results/sei_low_fraction_network_v3"
OUT = ROOT/"results/sei_network_robustness_v4"


def defect(mask, removed):
    damaged = mask & ~removed
    # Redistribute the same Li3N volume into a plane away from the cut.
    room = np.flatnonzero(~damaged[12].ravel())
    count = int((removed & mask).sum())
    assert len(room) >= count
    damaged[12].flat[room[:count]] = True
    assert damaged.sum() == mask.sum() and not damaged[4][removed[4]].any()
    return damaged, count


def check_slab():
    phase = np.zeros((8, 4, 4), dtype=bool)
    phase[4:] = True
    field = np.where(phase, 1e-5, 1e-7)
    h, r = 1e-6, 2.
    expected = 8*h/(4*h/1e-5+4*h/1e-7+r)
    assert np.isclose(conductivity(field,0,phase=phase,voxel_cm=h,interface_asr=r), expected,
                      rtol=1e-10,atol=0)
    assert np.isclose(conductivity(field,2,phase=phase,voxel_cm=h,interface_asr=r),
                      field.mean(),rtol=1e-10,atol=0)


def main():
    check_slab()
    source=BASE/"summary.json"
    source_bytes=source.read_bytes()
    baseline=json.loads(source_bytes)
    assert baseline["inner_nm"]==80 and baseline["outer_nm"]==20
    low=baseline["literature"]["LiF"]["sigma_S_cm"]
    OUT.mkdir(exist_ok=True)
    cases=[]
    for parent in ("posts_1","two_axis_bridge_2","two_axis_bridge_3"):
        input_file=BASE/(parent+".npz")
        with np.load(input_file,allow_pickle=False) as data:
            mask=data["phase_index_zyx"].astype(bool)
        z,y,x=np.indices(mask.shape)
        variants={"intact":(mask,0),"one_post_cut":defect(mask,(z==4)&(x<8)&(y<8)),
                  "all_posts_cut":defect(mask,z==4)}
        for name,(geom,count) in variants.items():
            file=OUT/(parent+"_"+name+".npz")
            np.savez_compressed(file,phase_index_zyx=geom.astype(np.uint8))
            labels,_=label(geom)
            through=bool(np.any(np.intersect1d(labels[0],labels[-1])>0))
            assert through==(name!="all_posts_cut")
            rows=[]
            for r in (0.,1e-4,1e-2,1.):
                for nitride in ("alpha_Li3N","beta_Li3N"):
                    high=baseline["literature"][nitride]["sigma_S_cm"]
                    field=np.where(geom,high,low)
                    sig={d:conductivity(field,axis,phase=geom,interface_asr=r,voxel_cm=8e-6/16)
                         for d,axis in (("x",2),("y",1),("z",0))}
                    inner=8e-6/sig["z"]
                    rows.append(dict(nitride=nitride,local_interface_ASR_ohm_cm2=r,
                        conductivity_xyz_S_cm=sig,inner_ASR_ohm_cm2=inner,
                        film_ASR_ohm_cm2=inner+7,contact_ASR_headroom_ohm_cm2=baseline["budget_ASR"]-5-inner))
            for nitride in ("alpha_Li3N","beta_Li3N"):
                sequence=[row for row in rows if row["nitride"]==nitride]
                for axis in ("x","y","z"):
                    sig=[row["conductivity_xyz_S_cm"][axis] for row in sequence]
                    assert all(b<=a*(1+1e-7) for a,b in zip(sig,sig[1:]))
            cases.append(dict(parent=parent,defect=name,voxel_file=file.name,nitride_fraction=float(geom.mean()),
                              relocated_voxels=count,through_connected=through,results=rows,
                              source_voxels_sha256=hashlib.sha256(input_file.read_bytes()).hexdigest()))
    report=dict(source_sha256=hashlib.sha256(source_bytes).hexdigest(),cases=cases,
        inner_nm=80,outer_nm=20,assumed_outer_sigma_S_cm=4e-7,assumed_terminal_contact_ASR_ohm_cm2=2,
        ASR_budget=baseline["budget_ASR"],transport_inputs=baseline["literature"],
        checks=["single flat interface analytic z resistance", "transverse parallel solution",
                "fixed composition under defect relocation", "connectivity", "monotonicity"],
        scope="Local interface ASR values are sensitivity parameters, not measured. Terminals are equipotential. "
              "The film also has an assumed lumped ASR for external contacts, separate from internal voxel interfaces.")
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    for item in cases:
        row=next(r for r in item["results"] if r["nitride"]=="beta_Li3N" and r["local_interface_ASR_ohm_cm2"]==.01)
        print(item["parent"],item["defect"],round(row["film_ASR_ohm_cm2"],3),
              min(row["conductivity_xyz_S_cm"][d] for d in ("x","y")))


if __name__=="__main__":
    main()
