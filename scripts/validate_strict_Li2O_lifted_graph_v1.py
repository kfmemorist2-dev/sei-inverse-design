"""Independently compare the new-oxide graph with periodic nearest neighbors."""
from pathlib import Path
from collections import deque,Counter
from itertools import product
import hashlib,json,numpy as np
from pymatgen.core import Structure
ROOT=Path(__file__).resolve().parents[1]


def main():
    pointer=json.loads((ROOT/'results/strict_Li2O_periodic_path_graph_latest_stdout.json').read_bytes())
    path=ROOT/pointer['output']/'analysis.json';report=json.loads(path.read_bytes())
    ref=Structure.from_file(ROOT/'deployment/Li2O_strict_parent_endpoints_v1/perfect_reference_POSCAR')
    sites=[i for i,s in enumerate(ref) if s.specie.symbol=='Li']
    lengths=[r['hop_length_A'] for r in report['geometric_edges']]
    centers,neighbors,images,distances=ref.get_neighbor_list(max(lengths)+1e-6)
    brute=set()
    for i,j,n,d in zip(centers,neighbors,images,distances):
        if int(i) in sites and int(j) in sites and d>1e-8:
            if abs(d-lengths[0])>=1e-6:raise ValueError('Geometric edge is not in the single nearest Li shell')
            brute.add((int(i),int(j),tuple(map(int,np.rint(n)))))
    expanded=set()
    for r in report['geometric_edges']:
        i,j,n=r['source_vacancy_site'],r['target_vacancy_site'],tuple(r['image'])
        expanded.add((i,j,n));expanded.add((j,i,tuple(-x for x in n)))
    if expanded!=brute:raise ValueError('Independent neighbor enumeration differs from the symmetry orbit')
    if set(Counter(i for i,j,n in brute).values())!={6}:raise ValueError('Unexpected nearest-shell coordination')
    nodes={(i,n) for i in sites for n in product(range(-1,2),repeat=3)};adj={n:[] for n in nodes}
    for i,n in nodes:
        for a,b,hop in brute:
            if a==i:
                target=(b,tuple(x+y for x,y in zip(n,hop)))
                if target in nodes:adj[(i,n)].append(target)
    source=(sites[0],(0,0,0));seen={source};queue=deque([source])
    while queue:
        for n in adj[queue.popleft()]:
            if n not in seen:seen.add(n);queue.append(n)
    required={(i,(0,0,0)) for i in sites}|{(sites[0],tuple(sign if k==axis else 0 for k in range(3))) for axis in range(3) for sign in [-1,1]}
    if not required<=seen:raise ValueError('Finite lift does not reach the specified central/neighbor cells')
    result=dict(source_geometric_audit=path.relative_to(ROOT).as_posix(),source_geometric_audit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        independent_periodic_neighbor_search_matches_all_edges=True,directed_nearest_Li_edges=len(brute),degree_per_Li_site=6,hop_distance_A=lengths[0],
        finite_lifted_nodes=len(nodes),reachable_nodes=len(seen),all_central_sites_and_six_neighbor_cell_origins_reachable=True,
        finite_lift_does_not_replace_exact_integer_subgroup_proof=True,kinetic_network_verified=False,new_DFT_labels_generated=0,ionic_conductivity_S_cm=None,
        validator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (ROOT/'results/strict_Li2O_periodic_graph_independent_validation_v1.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))


if __name__=='__main__':main()
