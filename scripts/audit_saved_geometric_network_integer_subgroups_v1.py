"""Recheck six saved geometric candidate graphs against their original raw cells.

The result is about those frozen legacy geometries, not kinetic admission or
the later strict-parent oxide. No quantum calculation is performed.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,zipfile
import numpy as np
from pymatgen.core import Structure
from periodic_graph_contract import periodic_connectivity

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    source=ROOT/'results/Li_hop_networks_v1/networks.json';catalog=json.loads(source.read_text());rows=[]
    for entry in catalog['phases']:
        record=entry['source_archive'];archive=ROOT/'results/server_bundles'/record['file']
        if sha(archive)!=record['sha256']:raise ValueError('Original candidate cell archive changed')
        with zipfile.ZipFile(archive) as z:payload=z.read('campaigns/bulk_pilot_v1/'+entry['phase']+'/relax/CONTCAR')
        if hashlib.sha256(payload).hexdigest()!=entry['source_CONTCAR_sha256']:raise ValueError('Original candidate geometry changed')
        structure=Structure.from_str(payload.decode(),fmt='poscar');sites=[i for i,s in enumerate(structure) if s.specie.symbol=='Li']
        if sites!=entry['Li_sites']:raise ValueError('Li site inventory changed')
        edges=[];shells=[];first=None;first_proof=None
        for shell in entry['shells']:
            for edge in shell['new_edges']:
                i,j=edge['initial_primitive_site'],edge['final_primitive_site'];image=edge['image']
                if i not in sites or j not in sites:raise ValueError('Geometric edge touches a non-Li site')
                vector=(structure[j].frac_coords+np.array(image)-structure[i].frac_coords)@structure.lattice.matrix
                if abs(np.linalg.norm(vector)-edge['distance_A'])>1e-6:raise ValueError('Actual source-cell edge length differs')
                edges.append((i,j,image))
            proof=periodic_connectivity(sites,edges)
            shells.append(dict(maximum_distance_A=shell['maximum_distance_A'],cumulative_edges=len(edges),
                component_integer_groups=[{k:v for k,v in c.items() if k!='periodic_cycle_witnesses'} for c in proof['components']],
                single_connected_lifted_periodic_graph=proof['single_connected_lifted_periodic_graph']))
            if first is None and proof['single_connected_lifted_periodic_graph']:first=shell['maximum_distance_A'];first_proof=proof
        rows.append(dict(phase=entry['phase'],source_raw_CONTCAR_sha256=entry['source_CONTCAR_sha256'],source_archive_sha256=record['sha256'],
            original_first_rank_based_3D_radius_A=entry['first_single_connected_3D_radius_A'],
            exact_first_single_connected_3D_radius_A=first,first_radius_changed=first!=entry['first_single_connected_3D_radius_A'],
            shells=shells,first_single_connected_graph_proof=first_proof,
            source_scope='Original geometric candidate cell only; later strict parents/charged paths do not inherit this graph automatically',
            kinetic_network_verified=False,ionic_conductivity_S_cm=None))
    out=ROOT/'results/six_geometric_network_integer_subgroups_v1';out.mkdir(parents=True,exist_ok=False)
    report=dict(checked_utc=datetime.now(timezone.utc).isoformat(),source_graph_catalog=source.relative_to(ROOT).as_posix(),source_graph_catalog_sha256=sha(source),
        phases=rows,original_archives_and_cell_geometry_verified=True,new_DFT_calculations=0,kinetic_network_verified=False,
        original_reports_preserved=True,integer_contract_sha256=sha(ROOT/'scripts/periodic_graph_contract.py'),analyzer_sha256=sha(Path(__file__)))
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),phases=[dict(phase=r['phase'],old_radius_A=r['original_first_rank_based_3D_radius_A'],exact_radius_A=r['exact_first_single_connected_3D_radius_A'],changed=r['first_radius_changed']) for r in rows],kinetic_network_verified=False)))

if __name__=='__main__':main()
