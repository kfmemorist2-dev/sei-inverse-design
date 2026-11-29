"""Determine which carbonate hop classes are needed for geometric connectivity."""
import itertools
import json
from pathlib import Path
import zipfile

import numpy as np
from pymatgen.core import Structure

from audit_carbonate_NEB_terminal_v1 import audit
from collect_carbonate_NEB_terminal_v1 import ROOT, sha
from periodic_graph_contract import periodic_connectivity


def main():
    requests = ROOT/'results/Li_hop_symmetry_v1/requests.json'
    graph = next(x for x in json.loads(requests.read_bytes())['phases'] if x['phase']=='Li2CO3')
    campaign = ROOT/'campaigns/remaining_transport_classes_v1/manifest.json'
    cases = sorted((x for x in json.loads(campaign.read_bytes())['cases'] if x['phase']=='Li2CO3'),
                   key=lambda x:x['class_index'])
    accepted_path = ROOT/'results/carbonate_class2_NEB_actual_raw_audit_v1.json'
    receipt = ROOT/'results/carbonate_NEB_terminal_raw_evidence/job194979_archive195763/collection_receipt.json'
    accepted = audit(194979,receipt)
    if accepted!=json.loads(accepted_path.read_bytes()) or not accepted['full_path_raw_accepted']:
        raise ValueError('Actual accepted class2 path required')
    source = cases[2]['parent_archive']
    archive = ROOT/'results/server_bundles'/source['file']
    if sha(archive.read_bytes())!=source['sha256']:
        raise ValueError('Original carbonate cell archive differs')
    with zipfile.ZipFile(archive) as z:
        cell = z.read('campaigns/bulk_pilot_v1/Li2CO3/relax/CONTCAR')
    if sha(cell)!=graph['source_CONTCAR_sha256']:
        raise ValueError('Geometric and path parent cells differ')
    structure = Structure.from_str(cell.decode(),fmt='poscar')
    sites = [i for i,site in enumerate(structure) if site.specie.symbol=='Li']
    edges = {}
    for case, group in zip(cases,graph['classes'],strict=True):
        index = case['class_index']
        if case['source_requests_sha256']!=sha(requests.read_bytes()) or case['representative']!=group['representative'] or case['parent_archive']!=source:
            raise ValueError('Hop request lineage differs')
        edges[index] = []
        for member in group['members']:
            i,j,shift = member['initial_primitive_site'],member['final_primitive_site'],member['image']
            distance = np.linalg.norm((structure[j].frac_coords+shift-structure[i].frac_coords)@structure.lattice.matrix)
            if i not in sites or j not in sites or abs(distance-member['distance_A'])>1e-6:
                raise ValueError('Geometric edge differs from actual parent')
            edges[index].append((i,j,shift))
    subsets = []
    for n in range(1,len(edges)+1):
        for indices in itertools.combinations(edges,n):
            proof = periodic_connectivity(sites,[edge for index in indices for edge in edges[index]])
            subsets.append(dict(classes=list(indices),graph=proof))
    report = dict(actual_parent_archive_sha256=source['sha256'],actual_parent_CONTCAR_sha256=sha(cell),
                  geometric_requests_sha256=sha(requests.read_bytes()),campaign_manifest_sha256=sha(campaign.read_bytes()),
                  accepted_class2_audit_sha256=sha(accepted_path.read_bytes()),raw_verified_representative_classes=[2],
                  pending_representative_classes=[0,1],geometric_symmetry_members_not_independently_calculated=True,
                  subsets=subsets,complete_kinetic_network=False,ionic_conductivity_S_cm=None,
                  analyzer_sha256=sha(Path(__file__).read_bytes()))
    out = ROOT/'results/carbonate_class_coverage_periodic_graph_v1.json'
    with out.open('x',encoding='utf-8') as handle:
        json.dump(report,handle,indent=2)
    print(json.dumps([(r['classes'],[c['periodic_translation_rank'] for c in r['graph']['components']],
                        r['graph']['single_connected_lifted_periodic_graph']) for r in subsets]))


if __name__=='__main__':
    main()
