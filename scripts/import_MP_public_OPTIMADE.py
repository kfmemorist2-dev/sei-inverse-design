"""Import actual public MP coordinates; retain anion-mismatch candidates separately."""
from pathlib import Path
import hashlib,json
import numpy as np
from pymatgen.io.optimade import OptimadeStructureAdapter
from acquire_MP_crystal_catalog import export_document
from crystal_anion_contract import screen_oxalate_motif

ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def checked_OPTIMADE_structure(entry):
    a=entry['attributes']
    if a['dimension_types']!=[1,1,1] or a['nperiodic_dimensions']!=3 or a.get('structure_features'):raise ValueError('Only fully explicit ordered3D sources supported; no filling of disorder/vacancies')
    species={row['name']:row for row in a['species']}
    for name in a['species_at_sites']:
        row=species[name]
        if row['chemical_symbols']!=[name] or row['concentration']!=[1.0] or name in ['X','vacancy']:raise ValueError('Species aliases/partial occupancy require explicit separate conversion')
    if len(a['species_at_sites'])!=a['nsites'] or len(a['cartesian_site_positions'])!=a['nsites']:raise ValueError('Incomplete source positions')
    # Installed adapter assumes unit occupancy: validate it before calling it.
    s=OptimadeStructureAdapter.get_structure(entry)
    if not np.allclose(s.cart_coords,a['cartesian_site_positions'],atol=1e-10,rtol=0) or not np.allclose(s.lattice.matrix,a['lattice_vectors'],atol=1e-10,rtol=0):raise ValueError('Source coordinate conversion changed the actual cell/sites')
    return s


def main():
    root=ROOT/'inputs/crystal_catalog/materials_project_OPTIMADE';acquisitions=[]
    for formula in ['Li2SO3','Li2C2O4']:
        folder=root/formula;receipt_path=folder/'query_receipt.json';receipt=json.loads(receipt_path.read_text());response=folder/'response.json'
        if receipt.get('http_status')!=200 or receipt['authentication_sent'] or sha(response)!=receipt['sha256']:raise ValueError('Public response provenance differs')
        data=json.loads(response.read_text())
        if data['meta']['provider']['prefix']!='mp' or data['meta']['more_data_available'] or data.get('links',{}).get('next'):raise ValueError('Expected complete bounded public-MP query')
        exports=[]
        for entry in data['data']:
            s=checked_OPTIMADE_structure(entry);motif=screen_oxalate_motif(s)
            doc=dict(material_id=entry['id'],formula_pretty=entry['attributes']['chemical_formula_descriptive'],structure=s.as_dict(),deprecated=None,
                     original_provider_OPTIMADE_resource=entry,source_document_is_adapted_wrapper=True)
            row=export_document(doc,formula,folder,receipt,require_verified_nondeprecated=False);row['source']='MaterialsProject_OPTIMADE'
            row['metadata'].update(provider='MaterialsProject',retrieval_route='public_OPTIMADE',authentication_sent=False,raw_API_response_path=response.relative_to(ROOT).as_posix(),raw_API_response_sha256=sha(response),
                original_provider_resource_preserved_in_document=True,material_document_is_adapted_wrapper=True,source_query_receipt=receipt_path.relative_to(ROOT).as_posix(),
                source_query_receipt_sha256=sha(receipt_path),source_deprecation_status='not_exposed_by_OPTIMADE',upstream_properties_are_metadata_only=True,
                anion_motif_screen=motif,source_status='coordinate_candidate_only_not_project_DFT_or_experimental_measurement')
            exports.append(row)
        acquisitions.append(dict(formula=formula,files=exports,query_provenance=receipt,public_query_complete=True,absence_from_all_MP_or_experimental_literature_proven=False))
    output=ROOT/'results/crystal_database_v1/materials_project_OPTIMADE_acquisition_manifest.json'
    output.write_text(json.dumps(dict(source='MaterialsProject_OPTIMADE',credential_included=False,source_values_are_not_project_DFT_labels=True,acquisitions=acquisitions,importer_sha256=sha(Path(__file__))),indent=2),encoding='utf-8')
    print(json.dumps(dict(manifest=output.relative_to(ROOT).as_posix(),source_structures=sum(len(x['files']) for x in acquisitions),motif_candidates=[dict(id=r['source_id'],formula=x['formula'],oxalate_geometry_passed=r['metadata']['anion_motif_screen'].get('geometric_motif_passed')) for x in acquisitions for r in x['files']],project_DFT_labels_assigned=False)))


if __name__=='__main__':main()
