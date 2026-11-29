"""Reduce calculation requests while retaining every periodic edge for kinetics."""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from build_Li_hop_networks import canonical,connectivity

ROOT=Path(__file__).resolve().parents[1]


def reduce_edges(structure,edges,tolerance_A=.001):
    edges=set(edges);maps=[]
    for operation in SpacegroupAnalyzer(structure,symprec=tolerance_A).get_symmetry_operations(cartesian=False):
        rotation=np.rint(operation.rotation_matrix).astype(int)
        if not np.allclose(rotation,operation.rotation_matrix,atol=1e-7):raise ValueError('Nonintegral lattice symmetry')
        mapping={};shifts={}
        for i,site in enumerate(structure):
            transformed=operation.operate(site.frac_coords)
            candidates=[j for j,s in enumerate(structure) if s.specie==site.specie]
            distances=structure.lattice.get_all_distances([transformed],structure.frac_coords[candidates])[0]
            k=int(np.argmin(distances));j=candidates[k]
            if distances[k]>tolerance_A:raise ValueError('Symmetry does not preserve actual atomic geometry')
            mapping[i]=j;shifts[i]=np.rint(transformed-structure[j].frac_coords).astype(int)
        if len(set(mapping.values()))!=len(structure):raise ValueError('Nonbijective site symmetry')
        maps.append((rotation,mapping,shifts))
    parent={e:e for e in edges}
    def find(e):
        while parent[e]!=e:parent[e]=parent[parent[e]];e=parent[e]
        return e
    for edge in edges:
        i,j,image=edge
        for rotation,mapping,shifts in maps:
            target=canonical(mapping[i],mapping[j],shifts[j]+rotation@np.array(image)-shifts[i])
            if target not in edges:raise ValueError('Selected candidate edge set not closed under crystal symmetry')
            a,b=find(edge),find(target)
            if a!=b:parent[max(a,b)]=min(a,b)
    groups={}
    for edge in sorted(edges):groups.setdefault(find(edge),[]).append(edge)
    return list(groups.values()),len(maps)


def main():
    source=ROOT/'results/Li_hop_networks_v1/networks.json';data=json.loads(source.read_text());rows=[]
    for row in data['phases']:
        record=row['source_archive'];archive=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Bulk source differs')
        with zipfile.ZipFile(archive) as z:payload=z.read('campaigns/bulk_pilot_v1/'+row['phase']+'/relax/CONTCAR')
        if hashlib.sha256(payload).hexdigest()!=row['source_CONTCAR_sha256']:raise ValueError('Geometry differs')
        structure=Structure.from_str(payload.decode(),fmt='poscar');edges=[]
        radius=row['first_single_connected_3D_radius_A']
        if radius is None:raise ValueError('No connected candidate network within enumerated range')
        for shell in row['shells']:
            if shell['maximum_distance_A']>radius+.001:break
            edges.extend(canonical(e['initial_primitive_site'],e['final_primitive_site'],e['image']) for e in shell['new_edges'])
        groups,nops=reduce_edges(structure,edges)
        expanded=[e for group in groups for e in group]
        if set(expanded)!=set(edges):raise ValueError('Symmetry reduction lost graph edges')
        report=connectivity(row['Li_sites'],expanded)
        if not report['single_connected_3D_network']:raise ValueError('Expanded graph lost periodic connectivity')
        def serialize(edge):
            i,j,image=edge
            vector=structure.lattice.get_cartesian_coords(structure[j].frac_coords+np.array(image)-structure[i].frac_coords)
            return dict(initial_primitive_site=i,final_primitive_site=j,image=list(image),
                displacement_A=vector.tolist(),distance_A=float(np.linalg.norm(vector)))
        rows.append(dict(phase=row['phase'],source_CONTCAR_sha256=row['source_CONTCAR_sha256'],
            radius_A=radius,geometric_edges=len(edges),symmetry_operations=nops,
            calculation_request_classes=len(groups),classes=[dict(representative=serialize(group[0]),
                multiplicity=len(group),members=[serialize(e) for e in group],DFT_barrier_eV=None) for group in groups],
            expanded_graph_connectivity=report,all_classes_geometric_only=True,
            defective_relaxed_endpoint_symmetry_verified=False,ionic_conductivity_S_cm=None))
    out=ROOT/'results/Li_hop_symmetry_v1';out.mkdir(exist_ok=False)
    (out/'requests.json').write_text(json.dumps(dict(source_network_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),phases=rows),indent=2))
    lines=['# 六相迁移路径的晶体对称计算请求','',
        '对独立DFT体相几何的实际空间群操作逐个核对元素、位点双射及周期像映射。约简只减少待算代表路径；完整周期边、方向和重数全部保留，展开后重新验证三维连通，不能用代表边直接替代输运网络。','',
        '| 相 | 三维候选图边数 | 对称操作数 | 独立几何请求类数 |','|---|---:|---:|---:|']
    for row in rows:lines.append(f"| {row['phase']} | {row['geometric_edges']} | {row['symmetry_operations']} | {row['calculation_request_classes']} |")
    lines+=['','这不是已完成NEB清单。缺陷端点能否保持相应局部极小值、鞍点及缺陷弛豫后的等价性仍须核查；不同位点的端点能量和正反势垒分别保留。AgF/Ag₂S无本征Li，不包含在本征Li跳跃图中。']
    (out/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Symmetry-reduced six networks; expanded periodic topology retained')


if __name__=='__main__':main()
