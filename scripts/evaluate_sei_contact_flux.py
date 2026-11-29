"""Resolve current spreading through a finite SEI outer layer and heterogeneous contacts."""
import hashlib
import itertools
import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import ROOT, conductivity

SOURCE = ROOT/"results/sei_network_robustness_v4"
OUT = ROOT/"results/sei_contact_flux_v5"
VOXEL_CM = 5e-7


def flux_statistics(face, nominal_mA_cm2):
    relative = face / face.mean()
    return {
        "effective_area_fraction": float(relative.sum()**2 / (relative.size*np.sum(relative**2))),
        "peak_to_mean": float(relative.max()),
        "p95_to_mean": float(np.quantile(relative,.95)),
        "peak_mA_cm2": float(relative.max()*nominal_mA_cm2),
    }


def verify():
    shape = (20, 4, 4)
    field = np.full(shape, 1e-6)
    field[16:] = 4e-7
    sigma, left, right = conductivity(field,0,voxel_cm=VOXEL_CM,
                                       terminal_asr=(1.,1.),return_flux=True)
    analytic_asr = 16*VOXEL_CM/1e-6+4*VOXEL_CM/4e-7+2
    assert np.isclose(shape[0]*VOXEL_CM/sigma, analytic_asr, rtol=1e-10)
    assert np.isclose(flux_statistics(left,1)["effective_area_fraction"],1)
    assert np.isclose(flux_statistics(right,1)["peak_to_mean"],1)


def main():
    verify()
    source = (SOURCE/"summary.json").read_bytes()
    old = json.loads(source)
    target = json.loads((ROOT/"config/sei_inverse_targets_v1.json").read_bytes())
    current = target["current_density_mA_cm2"]
    limit = target["sei_polarization_budget_mV"]/current
    input_conductivity = old["transport_inputs"]
    OUT.mkdir(exist_ok=True)
    results=[]
    for case in old["cases"]:
        if case["defect"]=="all_posts_cut":
            continue
        path=SOURCE/case["voxel_file"]
        with np.load(path,allow_pickle=False) as data:
            mask=data["phase_index_zyx"].astype(bool)
        assert mask.shape==(16,16,16)
        # Block the Li-side terminal area over one of four nitride posts.
        blocked=np.zeros(mask.shape[1:],dtype=bool)
        blocked[:8,:8]=mask[0,:8,:8]
        assert blocked.any()
        low=input_conductivity["LiF"]["sigma_S_cm"]
        for nitride in ("alpha_Li3N","beta_Li3N"):
            high=input_conductivity[nitride]["sigma_S_cm"]
            inner=np.where(mask,high,low)
            for outer in (4e-7,1e-6,1e-5):
                field=np.concatenate((inner,np.full((4,*mask.shape[1:]),outer)))
                for blocked_post, local_asr in itertools.product((False,True),(0.,.1,1.)):
                    inlet=np.where(blocked & blocked_post,np.inf,local_asr)
                    sigma,flux_li,flux_el=conductivity(field,0,voxel_cm=VOXEL_CM,
                         terminal_asr=(inlet,local_asr),return_flux=True)
                    if blocked_post:
                        assert np.all(flux_li[blocked]==0)
                    asr=field.shape[0]*VOXEL_CM/sigma
                    pair=dict(parent=case["parent"], internal_defect=case["defect"],
                        nitride=nitride, fraction=case["nitride_fraction"],
                        source_voxels_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                        outer_sigma_S_cm=outer, blocked_one_li_contact=blocked_post,
                        local_terminal_ASR_ohm_cm2=local_asr,
                        blocked_fraction_of_terminal=float(blocked.mean()) if blocked_post else 0.,
                        film_ASR_ohm_cm2=asr, meets_budget=asr<=limit,
                        lithium_side=flux_statistics(flux_li,current),
                        electrolyte_side=flux_statistics(flux_el,current))
                    if nitride=="beta_Li3N" and outer==4e-7 and local_asr==1.:
                        name=f"{case['parent']}_{case['defect']}_blocked{int(blocked_post)}.npz"
                        np.savez_compressed(OUT/name,Li_current_relative=flux_li/flux_li.mean(),
                                            electrolyte_current_relative=flux_el/flux_el.mean(),
                                            li_blocked=blocked & blocked_post)
                        pair["flux_file"]=name
                    results.append(pair)
    print("scenarios",len(results),"pass",sum(r["meets_budget"] for r in results))
    for r in results:
        if r["nitride"]=="beta_Li3N" and r["outer_sigma_S_cm"]==4e-7 and r["internal_defect"]=="intact" and r["parent"]=="two_axis_bridge_2":
            print(r["parent"],r["local_terminal_ASR_ohm_cm2"],r["blocked_one_li_contact"],round(r["film_ASR_ohm_cm2"],4),
                  round(r["lithium_side"]["peak_to_mean"],3),
                  round(r["electrolyte_side"]["peak_to_mean"],3))
    case=next(row for row in old["cases"] if row["parent"]=="two_axis_bridge_2" and row["defect"]=="intact")
    with np.load(SOURCE/case["voxel_file"],allow_pickle=False) as data:
        mask=data["phase_index_zyx"].astype(bool)
    inner=np.where(mask,input_conductivity["beta_Li3N"]["sigma_S_cm"],input_conductivity["LiF"]["sigma_S_cm"])
    blocked=np.zeros(mask.shape[1:],dtype=bool)
    blocked[:8,:8]=mask[0,:8,:8]
    requirements=[]
    for obstructed in (False,True):
        contact_map=np.where(blocked & obstructed,np.inf,.1)
        def residual(log_sigma):
            field=np.concatenate((inner,np.full((4,*mask.shape[1:]),np.exp(log_sigma))))
            value=conductivity(field,0,voxel_cm=VOXEL_CM,terminal_asr=(contact_map,.1))
            return field.shape[0]*VOXEL_CM/value-limit
        root=brentq(residual,np.log(1e-6),np.log(1e-5),xtol=1e-8)
        assert abs(residual(root))<1e-6
        requirements.append(dict(blocked_one_li_contact=obstructed,
            outer_sigma_S_cm=float(np.exp(root)), local_terminal_ASR_ohm_cm2=.1,
            parent=case["parent"],nitride="beta_Li3N",budget_residual_ohm_cm2=residual(root)))
    print("outer thresholds", requirements)
    report=dict(source_sha256=hashlib.sha256(source).hexdigest(),literature=input_conductivity,
        nominal_current_mA_cm2=current,budget_ASR_ohm_cm2=limit,inner_nm=80,outer_nm=20,
        local_terminal_ASR_per_open_face_ohm_cm2=[0.,.1,1.],
        internal_interfaces="ideal",voxel_spacing_cm=VOXEL_CM,outer_sigma_thresholds=requirements,
        assumptions="Outer layer has finite isotropic conductivity and resolves lateral spreading. "
        "The spatial terminal ASR is an assumed local law. The local ASR at each end sums to the macroscopic series term only "
        "in the homogeneous uniform-current limit. No charge-transfer kinetics or precipitation claims.",
        verification=["analytic homogeneous layers with terminal ASR", "terminal current balance",
                      "zero flux through blocked faces"], results=results)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")


if __name__=="__main__":
    main()
