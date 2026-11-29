"""Exact translation subgroups of a periodic quotient graph, with closed-walk witnesses.

Rank three alone does not prove a single connected lifted graph: an index-eight
translation subgroup describes eight distinct infinite components.
"""
from collections import deque
import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

def periodic_connectivity(nodes,edges):
    nodes=list(nodes)
    if not nodes or len(set(nodes))!=len(nodes):raise ValueError('Unique nonempty quotient sites required')
    adjacency={i:[] for i in nodes}
    for i,j,image in edges:
        raw=np.asarray(image)
        if raw.shape!=(3,) or not np.isfinite(raw.astype(float)).all() or not np.all(raw==raw.astype(int)):
            raise ValueError('Exact finite integer cell images required')
        if i not in adjacency or j not in adjacency:raise ValueError('Edge references an absent site')
        vector=raw.astype(int);adjacency[i].append((j,vector));adjacency[j].append((i,-vector))
    remaining=set(nodes);components=[]
    while remaining:
        start=min(remaining);potentials={start:np.zeros(3,int)};paths={start:[]};queue=deque([start]);cycles={}
        while queue:
            i=queue.popleft()
            for j,image in adjacency[i]:
                step=(i,j,tuple(int(x) for x in image));proposed=potentials[i]+image
                if j not in potentials:
                    potentials[j]=proposed;paths[j]=paths[i]+[step];queue.append(j)
                else:
                    vector=tuple(int(x) for x in proposed-potentials[j])
                    if any(vector) and vector not in cycles:
                        reverse=[(v,u,tuple(-x for x in shift)) for u,v,shift in reversed(paths[j])]
                        walk=paths[i]+[step]+reverse
                        cursor=start;total=np.zeros(3,int)
                        for u,v,shift in walk:
                            if u!=cursor:raise ValueError('Closed-walk witness disconnected')
                            cursor=v;total+=np.array(shift,int)
                        if cursor!=start or tuple(total)!=vector:raise ValueError('Incorrect cycle translation witness')
                        cycles[vector]=walk
        remaining.difference_update(potentials)
        basis=hermite_normal_form(Matrix(list(cycles)).T) if cycles else Matrix.zeros(3,0)
        rank=basis.cols;index=abs(int(basis.det())) if rank==3 else None
        components.append(dict(sites=sorted(potentials),periodic_translation_rank=rank,
            translation_subgroup_HNF_columns=[[int(basis[row,col]) for row in range(3)] for col in range(rank)],
            translation_subgroup_index_in_Z3=index,
            periodic_cycle_witnesses=[dict(translation=list(vector),root=start,
                directed_hops=[dict(source=u,target=v,image=list(shift)) for u,v,shift in walk]) for vector,walk in sorted(cycles.items())]))
    connected=len(components)==1 and components[0]['translation_subgroup_index_in_Z3']==1
    return dict(components=components,connected_primitive_site_graph=len(components)==1,
        all_sites_in_3D_periodic_components=all(c['periodic_translation_rank']==3 for c in components),
        single_connected_3D_network=connected,
        single_connected_lifted_periodic_graph=connected,
        translation_subgroups_computed_with_exact_integers=True)
