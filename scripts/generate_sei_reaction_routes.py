"""Generate mass-balanced SEI formation hypotheses and provide a supervised route ranker."""
import argparse
import hashlib
import itertools
import json

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from screen_sei_inverse_design import PHASE_DB, ROOT, atoms, reaction_evidence

# Route templates are chemical limits or manufacturing operations, with source scope retained.
EDGES = [
    dict(id="nitride", reactants={"Li":6,"N2":1}, products={"Li3N":2}, creates=["Li3N"],
         stage="inner", source="https://doi.org/10.1021/acsami.3c04897", scope="nitride formation precedent"),
    dict(id="mgfluoride", reactants={"MgF2":1,"Li":2},products={"LiF":2,"Mg":1},creates=["LiF"],
         stage="inner",source="https://doi.org/10.1038/s41467-023-44161-7",
         scope="formal conversion, subsequent Mg alloying possible"),
    dict(id="cufluoride",reactants={"CuF2":1,"Li":2},products={"LiF":2,"Cu":1},creates=["LiF"],
         stage="inner",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC10141561/",
         scope="formal conversion, metal product retained"),
    dict(id="mixed_plasma", creates=["LiF","Li3N"], stage="inner",
         source="https://doi.org/10.1021/acsaem.5c02825",
         scope="hybrid coating precedent; plasma speciation, yields and 3D topology unquantified"),
    dict(id="polymer_overlayer", creates=["compliant_outer_film"],stage="outer",
         source="https://doi.org/10.1039/D0TA05372D",
         scope="polymer-rich outer region precedent in a different process; combined overcoating unverified"),
]


def audited_edges():
    for witness in reaction_evidence():
        if hashlib.sha256((ROOT / witness["source"]).read_bytes()).hexdigest() != witness["source_sha256"]:
            raise ValueError(f"Reaction evidence changed: {witness['calculation']}")
        if witness["reaction_energy_eV"] < 0:
            yield dict(witness, id=witness["calculation"], stage="inner",
                       creates=sorted(witness["products"]),
                       evidence_type="audited_bulk_thermodynamic_witness")


def generate(inner_target, edges):
    inner=[r for r in edges if r["stage"]=="inner"]
    outer=next(r for r in edges if r["stage"]=="outer")
    for edge in edges:
        if "reactants" in edge:
            assert atoms(edge["reactants"])==atoms(edge["products"])
    for size in (1,2):
        for steps in itertools.permutations(inner,size):
            produced=set().union(*(set(r["creates"]) for r in steps))
            if not inner_target <= produced:
                continue
            if size>1 and any(inner_target <= set(r["creates"]) for r in steps):
                continue
            metals=sorted({p for r in steps for p in r.get("products",{}) if p in ("Ag","Cu","Mg")})
            yield dict(id="+".join(r["id"] for r in (*steps,outer)),
                       steps=[r["id"] for r in (*steps,outer)], possible_metal_products=metals,
                       additional_inner_products=sorted(produced-inner_target),
                       bonded_layer_order_verified=False, measured_yield=None, reaction_barriers=None)


def fit_route_scorer(x, labels, hidden=8):
    """Fit a one-hidden-layer ranker on labeled observed outcomes only."""
    rows,width=x.shape
    if not rows or set(labels.tolist())!={0.,1.}:
        raise ValueError("The training fold needs both experimentally observed success and failure")
    rng=np.random.default_rng(21)
    initial=rng.normal(0,.1,width*hidden+2*hidden+1)
    def unpack(p):
        return p[:width*hidden].reshape(width,hidden),p[width*hidden:width*hidden+hidden],p[-hidden-1:-1],p[-1]
    def loss_grad(p):
        w,b,v,c=unpack(p)
        h=np.tanh(x@w+b)
        logits=h@v+c
        error=(expit(logits)-labels)/rows
        grad_hidden=(error[:,None]*v)*(1-h*h)
        value=float(np.mean(np.logaddexp(0,logits)-labels*logits))
        grad=np.r_[(x.T@grad_hidden).ravel(),grad_hidden.sum(axis=0),h.T@error,error.sum()]
        return value+1e-3*(p@p),grad+2e-3*p
    opt=minimize(loss_grad,initial,jac=True,method="L-BFGS-B")
    if not opt.success:
        raise RuntimeError(opt.message)
    w,b,v,c=unpack(opt.x)
    return lambda inputs:expit(np.tanh(inputs@w+b)@v+c)


def labeled_validation(path):
    observations=json.loads(path.read_bytes())
    if len({r["group"] for r in observations})<3:
        raise ValueError("Use at least three independent process or literature groups")
    if any(r["evidence_type"]!="measured_exact_architecture_and_metrics" or not r["source"]
           for r in observations):
        raise ValueError("Training data must contain measured target outcomes and sources")
    features=np.array([r["features"] for r in observations],dtype=float)
    labels=np.array([r["success"] for r in observations],dtype=float)
    if features.ndim!=2 or not np.isfinite(features).all() or not set(labels)<= {0.,1.}:
        raise ValueError("Use a consistent finite feature vector and binary measured outcomes")
    groups=np.array([r["group"] for r in observations])
    scores=[]
    for group in sorted(set(groups)):
        train=groups!=group
        mean=features[train].mean(axis=0)
        scale=features[train].std(axis=0)
        scale[scale==0]=1
        predict=fit_route_scorer((features[train]-mean)/scale,labels[train])
        scores.extend(dict(group=group,probability=float(p),observed=int(y))
                      for p,y in zip(predict((features[~train]-mean)/scale),labels[~train]))
    return scores


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observations",type=lambda value:ROOT/value)
    args=parser.parse_args()
    out=ROOT/"results/sei_inverse_network_v1"
    out.mkdir(exist_ok=True)
    edges=[*EDGES, *audited_edges()]
    candidates=list(generate({"LiF","Li3N"}, edges))
    assert len({r["id"] for r in candidates})==len(candidates)
    assert all(r["steps"][-1]=="polymer_overlayer" for r in candidates)
    alternate_targets=[]
    for target in ({"Li2O","LiH"}, {"Li2O","Li3P"}, {"Li2S","Ag"}):
        alternate_targets.append(dict(inner=sorted(target), outer="compliant_outer_film",
                                      candidates=list(generate(target, edges))))
    output=dict(target=dict(inner=["LiF","Li3N"],outer="compliant_outer_film",
                    topology="through-connected with in-plane bridges",
                    verified_by_synthesis=False),
                templates=edges,candidates=candidates,alternate_targets=alternate_targets,
                crystal_db_sha256=hashlib.sha256(PHASE_DB.read_bytes()).hexdigest(),
                neural_validation=(
                    labeled_validation(args.observations) if args.observations else None),
                feature_contract=["process family / setpoints", "precursor and phase descriptors",
                    "target phase fractions and layer thicknesses", "three directional connectivity targets",
                    "ASR, leakage, wet damage acceptance thresholds"],
                supervision="Use group-separated measured formation, spatial structure and performance. "
                            "Conservation and process-order checks are outside the neural ranker.")
    (out/"routes.json").write_text(json.dumps(output,indent=2,allow_nan=False),encoding="utf-8")
    print("Enumerated",len(candidates),"route hypotheses")


if __name__=="__main__":
    main()
