"""Geometric transport requests for independently identified DFT polymorphs.

No alpha-nitride or original phosphate transport label is transferred to these
structures. Actual vacancy endpoints and saddles still require calculation.
"""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from build_Li_hop_networks import canonical,connectivity
from reduce_Li_hop_symmetry import reduce_edges

ROOT=Path(__file__).resolve().parents[1]


def main():
    sources=[('beta_Li3N_ideal','results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json',194841),
             ('gamma_Li3PO4','results/gamma_phosphate_strict_GPU_geometry_v1/analysis.json',194844)]
    reports=[]
    for phase,audit_file,job in sources:
        audit_path=ROOT/audit_file;audit=json.loads(audit_path.read_text())
        if phase=='beta_Li3N_ideal':
            if not audit['raw_native_tensor_audit_passed'] or audit['parent_force_eV_A']>.005 or audit['parent_stress_component_GPa']>.05:raise ValueError('Beta parent audit not accepted')
        elif not audit['strict_parent_geometry_gate_accepted']:raise ValueError('Gamma parent audit not accepted')
        source=audit['source_archive'];archive=ROOT/'results/server_bundles'/source['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=source['sha256']:raise ValueError('Polymorph source differs')
        with zipfile.ZipFile(archive) as raw:
            payload=raw.read(f'campaigns/polymorph_relax_continuation_v1/{phase}/job_{job}/relax2/CONTCAR')
        structure=Structure.from_str(payload.decode(),fmt='poscar')
        symmetry=SpacegroupAnalyzer(structure,symprec=.001);dataset=symmetry.get_symmetry_dataset()
        expected_group=194 if phase=='beta_Li3N_ideal' else 62
        if dataset.number!=expected_group:raise ValueError('Actual polymorph identity changed')
        if any(site.species.num_atoms!=1 for site in structure):raise ValueError('Partial occupancy requires a separate explicit defect model')
        nodes=[i for i,site in enumerate(structure) if site.specie.symbol=='Li'];edges={}
        for i in nodes:
            for neighbor in structure.get_neighbors(structure[i],6.0):
                if neighbor.specie.symbol=='Li':edges[canonical(i,neighbor.index,neighbor.image)]=float(neighbor.nn_distance)
        shells=[]
        for edge in sorted(edges,key=lambda e:(edges[e],e)):
            distance=edges[edge]
            if not shells or distance-shells[-1]['maximum_distance_A']>.001:shells.append(dict(minimum_distance_A=distance,maximum_distance_A=distance,edges=[]))
            shells[-1]['maximum_distance_A']=distance;shells[-1]['edges'].append(edge)
        expanded=[];selected=None
        for shell in shells:
            expanded.extend(shell['edges']);shell['connectivity']=connectivity(nodes,expanded)
            if selected is None and shell['connectivity']['single_connected_3D_network']:selected=(list(expanded),shell['maximum_distance_A'])
        if selected is None:raise ValueError('No 3D candidate network within 6 Angstrom: retain explicit failure')
        requested,radius=selected;groups,nops=reduce_edges(structure,requested)
        all_members=[edge for group in groups for edge in group]
        if len(all_members)!=len(set(all_members)) or set(all_members)!=set(requested):raise ValueError('Symmetry reduction changed edge membership')
        graph=connectivity(nodes,all_members)
        if not graph['single_connected_3D_network']:raise ValueError('Expanded periodic graph lost connectivity')
        def encode(edge):
            i,j,image=edge;v=structure.lattice.get_cartesian_coords(structure[j].frac_coords+np.array(image)-structure[i].frac_coords)
            return dict(initial_parent_site=i,final_parent_site=j,image=list(image),displacement_A=v.tolist(),distance_A=float(np.linalg.norm(v)))
        orbits={}
        for i in nodes:orbits.setdefault(str(dataset.equivalent_atoms[i]),[]).append(i)
        reports.append(dict(phase=phase,parent_atoms=len(structure),space_group=int(dataset.number),Li_sites=nodes,Li_site_orbits=orbits,
            source_archive=source,parent_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),parent_audit=audit_file,
            parent_audit_sha256=hashlib.sha256(audit_path.read_bytes()).hexdigest(),strict_parent_geometry_accepted=True,
            all_sites_full_occupancy=True,experimental_partial_occupancy_beta_model=False if phase=='beta_Li3N_ideal' else None,
            search_radius_A=6.0,first_single_connected_3D_radius_A=radius,symmetry_operations=nops,
            shells=[dict(minimum_distance_A=s['minimum_distance_A'],maximum_distance_A=s['maximum_distance_A'],
                new_edges=[encode(e) for e in s['edges']],connectivity=s['connectivity']) for s in shells],
            calculation_request_classes=len(groups),geometric_edges=len(requested),
            classes=[dict(representative=encode(g[0]),multiplicity=len(g),members=[encode(e) for e in g],
                DFT_barrier_eV=None,defective_endpoint_symmetry_verified=False) for g in groups],
            expanded_graph_connectivity=graph,kinetic_connectivity_verified=False,
            inherited_transport_labels_from_other_polymorphs=False,DFT_endpoint_jobs_submitted=False,
            ionic_conductivity_S_cm=None,production_transport_admitted=False))
    output=ROOT/'results/polymorph_Li_hop_requests_v1';output.mkdir(exist_ok=False)
    report=dict(phases=reports,new_quantum_calculations=0,all_candidates_geometric_only=True,
        executed_analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (output/'requests.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    lines=['# 两种新增晶型的独立迁移候选','',
        '使用通过严格母体几何验收的实际DFT CONTCAR；逐核源归档与审计报告SHA。保持Li位点、周期像、方向、对称重数和展开后晶格平移连通性。','',
        '| 晶型 | 原子数 | Li位点轨道数 | 首次三维几何连通半径 / Å | 周期边数 | 几何请求类数 |',
        '|---|---:|---:|---:|---:|---:|']
    for r in reports:lines.append(f"| {r['phase']} | {r['parent_atoms']} | {len(r['Li_site_orbits'])} | {r['first_single_connected_3D_radius_A']:.5f} | {r['geometric_edges']} | {r['calculation_request_classes']} |")
    lines+=['','β-Li₃N是理想满占位P63/mmc参考，不能代替实验部分占位结构；γ-Li₃PO₄是Pnma参考，不能套用原SG31磷酸盐的通道。',
        '6Å搜索和首次三维几何连通只规定这一批计算请求，并不证明不存在更长而更快的路径。通道是否有局部极小端点和可通行鞍点仍未知。',
        '这些不是新势垒、电导率、平衡缺陷浓度或已提交的DFT任务。与α-Li₃N及原磷酸盐的在途任务分别保存；不增加当前GPU队列负担。']
    (output/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps([dict(phase=r['phase'],space_group=r['space_group'],classes=r['calculation_request_classes'],radius_A=r['first_single_connected_3D_radius_A'],edges=r['geometric_edges']) for r in reports]))


if __name__=='__main__':main()
