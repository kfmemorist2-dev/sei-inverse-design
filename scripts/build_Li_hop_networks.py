"""Geometric periodic hop candidates, with cycle translations rather than direction guesses."""
from pathlib import Path
from collections import deque
import hashlib
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from periodic_graph_contract import periodic_connectivity

ROOT=Path(__file__).resolve().parents[1]


def canonical(i,j,image):
    image=tuple(int(x) for x in image)
    return min((int(i),int(j),image),(int(j),int(i),tuple(-x for x in image)))


def connectivity(nodes,edges):
    return periodic_connectivity(nodes,edges)


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    reports=[]
    for phase in ['LiF','Li2S','Li2O','Li3N','Li2CO3','Li3PO4']:
        record=next(r for r in catalog['archives'] if r['phase']==phase and not r.get('kind'))
        archive=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Bulk archive differs')
        with zipfile.ZipFile(archive) as z:payload=z.read('campaigns/bulk_pilot_v1/'+phase+'/relax/CONTCAR')
        structure=Structure.from_str(payload.decode(),fmt='poscar')
        nodes=[i for i,s in enumerate(structure) if s.specie.symbol=='Li'];edges={}
        for i in nodes:
            for neighbor in structure.get_neighbors(structure[i],6.0):
                if neighbor.specie.symbol!='Li':continue
                key=canonical(i,neighbor.index,neighbor.image)
                edges[key]=float(neighbor.nn_distance)
        ordered=sorted(edges,key=lambda k:(edges[k],k));shells=[]
        for key in ordered:
            distance=edges[key]
            if not shells or distance-shells[-1]['maximum_distance_A']>.001:
                shells.append(dict(minimum_distance_A=distance,maximum_distance_A=distance,edges=[]))
            shells[-1]['maximum_distance_A']=distance;shells[-1]['edges'].append(key)
        accumulated=[];first=None
        for shell in shells:
            accumulated.extend(shell['edges']);shell['connectivity']=connectivity(nodes,accumulated)
            shell['cumulative_edges']=len(accumulated)
            shell['new_edges']=[dict(initial_primitive_site=i,final_primitive_site=j,image=list(image),distance_A=edges[(i,j,image)]) for i,j,image in shell.pop('edges')]
            if first is None and shell['connectivity']['single_connected_3D_network']:first=shell['maximum_distance_A']
        reports.append(dict(phase=phase,source_archive=record,source_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),
            primitive_atoms=len(structure),Li_sites=nodes,radius_A=6.0,shells=shells,
            first_single_connected_3D_radius_A=first,all_candidates_geometric_only=True,
            symmetry_reduction_performed=False,NEB_paths_completed_from_this_enumeration=0,
            saddle_connectivity_verified=False,carrier_concentration=None,ionic_conductivity_S_cm=None))
    out=ROOT/'results/Li_hop_networks_v1';out.mkdir(exist_ok=False)
    (out/'networks.json').write_text(json.dumps(dict(phases=reports,scope='Geometric periodic candidate graph, not a kinetic network or transport label'),indent=2))
    lines=['# 含锂相的周期跳跃候选网络','',
        '从各相独立DFT弛豫晶胞枚举6 Å内Li–Li周期边；通过闭合路径的晶格平移秩检验周期连通。保留全部有向位移身份对应的无向边，未做对称约简。几何边尚未证明具有可通行鞍点。','',
        '| 相 | 最短壳层距离 / Å | 最短壳层各分量平移秩 | 首次单一三维连通半径 / Å |',
        '|---|---:|---|---:|']
    for row in reports:
        first=row['shells'][0];ranks=[c['periodic_translation_rank'] for c in first['connectivity']['components']]
        radius=row['first_single_connected_3D_radius_A']
        lines.append(f"| {row['phase']} | {first['maximum_distance_A']:.5f} | {ranks} | {radius if radius is not None else '6 Å内未达'} |")
    lines+=['','后续按晶体对称性约简、端点稳定性和NEB验证筛选真正跃迁边。单路径势垒不能证明整个候选图的动力学连通，更不能在缺陷平衡浓度未知时换算绝对电导率。alpha-Li₃N的现有任务只覆盖基面，需单独验证跨层路径。']
    (out/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Enumerated six geometric periodic Li networks; no new transport labels')


if __name__=='__main__':main()
