"""Expand SEI composition coverage and run a multi-ratio 3D Li-ion transport sweep."""
import hashlib
import itertools
import json
import math
import sqlite3
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.ndimage import label

from compare_sei_3d import conductivity
from crystal_beta_Li3N_ingest import CALCULATION as BETA_CALCULATION, PHASE as BETA_PHASE
from optimize_sei_composites import ROOT, evaluate, partitions, stiffness, young
from homogenize_sei_voxels import homogenize
from screen_sei_inverse_design import atoms, read_db

RESULTS = ROOT/"results"
OUT = RESULTS/"sei_expanded_composite_v2"


def catalog(db, phases):
    source = RESULTS/"crystal_database_v1/sei_crystal_phases.sqlite"
    with read_db(source) as original:
        entries = original.execute("""
            SELECT s.id, s.formula, s.status, count(DISTINCT c.id)
            FROM single_phase s LEFT JOIN calculation_record c ON c.single_phase_id=s.id
            GROUP BY s.id ORDER BY s.id
        """).fetchall()
    db.executescript("""
        CREATE TABLE phase_catalog(id TEXT PRIMARY KEY, formula TEXT NOT NULL, structure_status TEXT NOT NULL,
            calculations INTEGER NOT NULL, usable_elastic INTEGER NOT NULL, design_pool INTEGER NOT NULL);
        CREATE VIEW phase_pair AS SELECT a.id AS p1,b.id AS p2,
            a.usable_elastic*b.usable_elastic AS elastic_inputs_complete
            FROM phase_catalog a JOIN phase_catalog b ON a.id<b.id WHERE a.design_pool AND b.design_pool;
        CREATE VIEW phase_triplet AS SELECT p.p1,p.p2,c.id AS p3,
            p.elastic_inputs_complete*c.usable_elastic AS elastic_inputs_complete
            FROM phase_pair p JOIN phase_catalog c ON p.p2<c.id WHERE c.design_pool;
    """)
    rows = [(*entry, int(entry[0] in phases),
             int(entry[2]=="ordered_level0_only" and entry[1] not in ("Li","Ag"))) for entry in entries]
    db.executemany("INSERT INTO phase_catalog VALUES (?,?,?,?,?,?)",rows)
    n = sum(r[-1] for r in rows)
    pair_count = db.execute("SELECT count(*) FROM phase_pair").fetchone()[0]
    triple_count = db.execute("SELECT count(*) FROM phase_triplet").fetchone()[0]
    assert pair_count==math.comb(n,2) and triple_count==math.comb(n,3)
    cu_mg = [dict(id=i,formula=f,status=s,calculations=c,usable_elastic=bool(e))
             for i,f,s,c,e,_ in rows if f.startswith(("Cu","Mg"))]
    return dict(phase_catalog_count=len(rows),ordered_design_pool=n,
                pairs_indexed=pair_count,triplets_indexed=triple_count,
                original_catalog_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                Cu_Mg_catalog=cu_mg)


def mechanical_designs(db, phases):
    tensors = {name: stiffness(r["B_GPa"], r["G_GPa"]) for name,r in phases.items()}
    settings = SimpleNamespace(thickness_nm=100,temperature_K=298.15,inner_min=100,outer_max=55)
    inputs = json.loads((ROOT/"config/composite_design_inputs_v1.json").read_bytes())
    db.execute("CREATE TABLE mechanical_design(id TEXT PRIMARY KEY, topology TEXT, phase_count INTEGER, mechanical_pass INTEGER, evidence_json TEXT)")
    rows = []
    for size in (2,3,4):
        grid = list(partitions(10,size,1))
        for mode in ("laminate","isotropic_mixture"):
            groups = itertools.permutations(phases,size) if mode=="laminate" else itertools.combinations(phases,size)
            for group in groups:
                values = [phases[p]["E_GPa"] for p in group]
                if size==4 and mode=="laminate" and not (values[0]>=100 and values[-1]<=55 and
                        all(a>b for a,b in zip(values,values[1:]))):
                    continue
                for tick in grid:
                    row = evaluate(group,tick,mode,phases,tensors,settings,inputs)
                    rows.append((row["id"],mode,size,row.get("mechanical_target_pass"),json.dumps(row,allow_nan=False)))
    db.executemany("INSERT INTO mechanical_design VALUES (?,?,?,?,?)",rows)
    return {f"{mode}_{size}":count for mode,size,count in db.execute(
        "SELECT topology,phase_count,count(*) FROM mechanical_design GROUP BY topology,phase_count")}


def models(n, width, seed):
    z,y,x = np.indices((n,n,n))
    count = width*n*n
    rng = np.random.default_rng(seed)
    flat = np.arange(n**3)
    random_order = rng.permutation(flat)
    grain_score = (z-(n-1)/2)**2+(y-(n-1)/2)**2+(x-(n-1)/2)**2
    def assigned(order):
        result = np.zeros(n**3,dtype=np.uint8)
        result[order[:count]]=1
        return result.reshape((n,n,n))
    # Every generated geometry has the same volume fraction at a given width.
    # Translated strips remain connected over consecutive planes for width >= 2.
    return {
        "cross_plane_laminate": (z<width).astype(np.uint8),
        "in_plane_ribbons": (x<width).astype(np.uint8),
        "columns": (((x+y)%n)<width).astype(np.uint8),
        "winding_channel": (((x-np.minimum(z,n-1-z))%n)<width).astype(np.uint8),
        "compact_cluster": assigned(np.argsort(grain_score.ravel(),kind="stable")),
        "random_uniform": assigned(random_order),
        "depth_biased": assigned(np.argsort((z/float(n)+2*rng.random(z.shape)).ravel())),
    }


def transport_designs(db):
    baseline = json.loads((RESULTS/"composite_3d_elastic_v1/integrated_screen.json").read_bytes())
    evidence = baseline["literature"]
    low = evidence["LiF"]["sigma_S_cm"]
    budget = baseline["budget_ASR_ohm_cm2"]
    out = OUT/"voxels"
    out.mkdir(exist_ok=True)
    db.execute("CREATE TABLE transport_scenario(id TEXT PRIMARY KEY, topology TEXT, nitride TEXT, fraction REAL, ASR_z REAL, evidence_json TEXT)")
    rows = []
    n = 8
    for width in range(1,n):
        for seed in (20261118,20261119,20261120):
            for topology,code in models(n,width,seed).items():
                if seed!=20261118 and topology not in ("random_uniform","depth_biased"):
                    continue
                f = width/n
                assert code.mean()==f
                name = f"{topology}_{width}of{n}_{seed}"
                path = out/(name+".npz")
                np.savez_compressed(path, phase_index_zyx=code, labels=["LiF","Li3N_scenario"])
                components,_ = label(code)
                spanning = bool(np.any(np.intersect1d(components[0],components[-1])>0))
                for nitride in ("alpha_Li3N","beta_Li3N"):
                    high = evidence[nitride]["sigma_S_cm"]
                    field = np.where(code,high/low,1.)
                    sig = {s:conductivity(field,ax)*low for ax,s in ((2,"x"),(1,"y"),(0,"z"))}
                    upper = f*high+(1-f)*low
                    lower = 1/(f/high+(1-f)/low)
                    assert all(lower*(1-1e-6)<=value<=upper*(1+1e-6) for value in sig.values())
                    if topology=="cross_plane_laminate":
                        assert np.isclose(sig["z"],lower,rtol=1e-7) and np.isclose(sig["x"],upper,rtol=1e-7)
                    if topology=="columns":
                        assert np.isclose(sig["z"],upper,rtol=1e-7) and spanning
                    for inner_nm,outer_nm in ((50,10),(80,20),(120,30)):
                        inner_cm = inner_nm*1e-7
                        inner_asr = inner_cm/sig["z"]
                        available = budget-inner_asr
                        result = dict(voxel_file=path.relative_to(OUT).as_posix(),sigma_Li_xyz_S_cm=sig,
                            inner_thickness_nm=inner_nm,outer_thickness_nm=outer_nm,z_percolates=spanning,
                            through_ASR_ohm_cm2=inner_asr,
                            in_plane_sheet_resistance_ohm_sq={k:1/(sig[k]*inner_cm) for k in ("x","y")},
                            z_efficiency_relative_to_parallel_limit=sig["z"]/upper,
                            min_outer_sigma_before_contact_loss_S_cm=outer_nm*1e-7/available if available>0 else None,
                            passes_inner_5ohm_cm2_scenario=inner_asr<=budget/2,
                            transference_number=None,electronic_conductivity=None,fracture=None,
                            scope="ideal contacts, scalar literature inputs; only the inorganic inner layer is resolved")
                        key = f"{name}_{nitride}_{inner_nm}"
                        rows.append((key,topology,nitride,f,inner_asr,json.dumps(result,allow_nan=False)))
    db.executemany("INSERT INTO transport_scenario VALUES (?,?,?,?,?,?)",rows)
    subset = [dict(id=i,topology=t,nitride=n,fraction=f,**json.loads(r))
              for i,t,n,f,_,r in rows if n=="beta_Li3N" and json.loads(r)["inner_thickness_nm"]==80]
    best = min(subset,key=lambda r:r["through_ASR_ohm_cm2"])
    smallest_tested_pass = min(r["fraction"] for r in subset if r["passes_inner_5ohm_cm2_scenario"])
    return dict(scenarios=len(rows),voxel_geometries=len(rows)//6,inputs=evidence,best_beta_ASR_grid=best,
                minimum_tested_beta_fraction_with_any_pass_at_80nm=smallest_tested_pass,
                at_12p5_percent=[r for r in subset if r["fraction"]==.125 and r["id"].split("_beta")[0].endswith("20261118")])


def source_elastic_reference(formula, c11,c12,c13,c33,c44,c66,source,scope):
    c = np.array([[c11,c12,c13,0,0,0],[c12,c11,c13,0,0,0],[c13,c13,c33,0,0,0],
                  [0,0,0,c44,0,0],[0,0,0,0,c44,0],[0,0,0,0,0,c66]])
    assert np.linalg.eigvalsh(c).min()>0
    s = np.linalg.inv(c)
    def parts(m):
        return np.trace(m[:3,:3]), m[0,1]+m[0,2]+m[1,2], np.trace(m[3:,3:])
    d,o,t=parts(c)
    ds,os,ts=parts(s)
    k = ((d+2*o)/9+1/(ds+2*os))/2
    g = ((d-o+3*t)/15+15/(4*ds-4*os+3*ts))/2
    return dict(formula=formula,B_GPa=k,G_GPa=g,E_GPa=young(k,g),Cij_GPa=c.tolist(),
                source=source,scope=scope)


def selected_voxel_elasticity(db, phases):
    db.execute("CREATE TABLE voxel_elastic(id TEXT PRIMARY KEY,evidence_json TEXT)")
    rows=[]
    beta=phases["project_polymorph:beta_Li3N_ideal"]
    for matrix in ("COD:9008667","literature:MgO_periclase","literature:MgF2_rutile"):
        tensors=np.array([stiffness(phases[matrix]["B_GPa"],phases[matrix]["G_GPa"]),
                           stiffness(beta["B_GPa"],beta["G_GPa"])])
        for width in (1,2,4):
            for family,geom in models(8,width,20261118).items():
                effective=homogenize(geom,tensors)
                shape=f"{family}_{width}of8_20261118"
                row=dict(matrix=matrix,dispersed_phase="project_polymorph:beta_Li3N_ideal",
                    fraction=width/8,topology=family,voxel_file=f"voxels/{shape}.npz",
                    voxel_label_map=[matrix,"project_polymorph:beta_Li3N_ideal"],
                    Cij_GPa=effective.tolist(),E_xyz_GPa=(1/np.diag(np.linalg.inv(effective))[:3]).tolist(),
                    fracture=None,scope="perfect-bond periodic elastic comparison")
                rows.append((f"{matrix}_{shape}",json.dumps(row)))
    db.executemany("INSERT INTO voxel_elastic VALUES (?,?)",rows)
    return len(rows)

def main():
    OUT.mkdir(exist_ok=True)
    old = json.loads((RESULTS/"composite_design_v1/summary.json").read_bytes())
    phases = old["phases"]
    if phases.get(BETA_PHASE, {}).get("calculation") != BETA_CALCULATION:
        raise ValueError("Refresh composite_design_v1 from the crystal database with the typed beta tensor")
    phases["literature:MgO_periclase"]=source_elastic_reference(
        "MgO",297.,95.2,95.2,297.,155.7,155.7,"https://pmc.ncbi.nlm.nih.gov/articles/PMC17603/",
        "Experimental ambient-pressure limit of cubic periclase Cij; separate literature phase instance")
    phases["literature:MgF2_rutile"]=source_elastic_reference(
        "MgF2",123.7,73.2,53.6,177.,55.2,95.1,
        "https://www.corning.com/media/worldwide/csm/documents/MgF2%20PI%20sheet.pdf",
        "Rutile crystal supplier property reference; separate sensitivity input, independent experimental uncertainty unavailable")
    routes = [
        dict(precursor="MgF2", reactants={"MgF2":1,"Li":2},products={"Mg":1,"LiF":2},
             source="https://doi.org/10.1038/s41467-023-44161-7",
             scope="conversion stoichiometry before alloying; Mg/Li-Mg may affect leakage if connected"),
        dict(precursor="CuF2",reactants={"CuF2":1,"Li":2},products={"Cu":1,"LiF":2},
             source="https://pmc.ncbi.nlm.nih.gov/articles/PMC10141561/",
             scope="formal conversion limit; experimentally relevant precursor; check metallic Cu distribution"),
    ]
    assert all(atoms(r["reactants"])==atoms(r["products"]) for r in routes)
    staged = OUT/"expanded_candidates.next.sqlite"
    if staged.exists():
        raise FileExistsError(staged)
    with closing(sqlite3.connect(staged)) as db, db:
        coverage = catalog(db,phases)
        mechanics = mechanical_designs(db,phases)
        transport = transport_designs(db)
        voxel_elastic_count=selected_voxel_elasticity(db,phases)
        db.execute("CREATE TABLE metadata(key TEXT PRIMARY KEY,value_json TEXT)")
        db.executemany("INSERT INTO metadata VALUES (?,?)",[
            ("elastic_input_evidence",json.dumps(phases)),("Cu_Mg_precursor_routes",json.dumps(routes)),
            ("transport_input_evidence",json.dumps(transport["inputs"])),
        ])
        assert db.execute("pragma integrity_check").fetchone()==("ok",)
    staged.replace(OUT/"expanded_candidates.sqlite")
    report = dict(coverage=coverage,elastic_phases=len(phases),mechanical_designs=mechanics,
                  calculated_mechanical_designs=sum(mechanics.values()), voxel_elastic_count=voxel_elastic_count,
                  physical_transport_preview=transport, Cu_Mg_conversion_routes=routes,
                  qualified_combined_optimum=None)
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(dict(pairs=coverage["pairs_indexed"],triplets=coverage["triplets_indexed"],
        mechanics=sum(mechanics.values()),three_dimensional_geometries=transport["voxel_geometries"],
        transport=transport["scenarios"],best_beta_grid=transport["best_beta_ASR_grid"]["id"])))


if __name__=="__main__":
    main()
