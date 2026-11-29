"""Read-only, credential-free-on-disk MP structure acquisition for Level 0.

Raw responses and material documents are preserved. Exported CIFs are explicitly
derived upstream calculated geometries, never experimental measurements or new
project DFT. Credentials are supplied through environment/settings or an external
configuration file; they are never command-line values or output artifacts.
"""
from pathlib import Path
from datetime import datetime,timezone
from collections import defaultdict
import argparse,hashlib,json,os,re
import numpy as np
import requests
from pymatgen.core import Composition,Structure,SETTINGS
from pymatgen.io.cif import CifWriter,CifParser

ROOT=Path(__file__).resolve().parents[1]
ENDPOINT='https://api.materialsproject.org/materials/summary/'
FIELDS='material_id,formula_pretty,composition,structure,symmetry,origins,database_IDs,theoretical,deprecated,last_updated,warnings'
def sha(data):return hashlib.sha256(data).hexdigest()
def save(path,value):path.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')


def credential(env_name=None,config_path=None):
    if env_name:return os.environ.get(env_name),dict(kind='environment',name=env_name)
    if config_path:
        path=config_path.expanduser().resolve()
        if path.is_relative_to(ROOT.resolve()):raise ValueError('Credential configuration must be outside the backed-up project')
        from ruamel.yaml import YAML
        from ruamel.yaml.error import YAMLError
        try:config=YAML(typ='safe').load(path.read_text(encoding='utf-8'))
        except YAMLError:raise ValueError('Invalid credential configuration format; file content suppressed') from None
        if not isinstance(config,dict):raise ValueError('Expected a configuration mapping')
        for name in ['MP_API_KEY','PMG_MAPI_KEY','MAPI_KEY']:
            if config.get(name):return str(config[name]),dict(kind='external_configuration',path=str(path),field=name)
        return None,dict(kind='external_configuration',configured=False)
    for name in ['MP_API_KEY','PMG_MAPI_KEY','MAPI_KEY']:
        if os.environ.get(name):return os.environ[name],dict(kind='environment',name=name)
    return SETTINGS.get('PMG_MAPI_KEY'),dict(kind='pymatgen_settings',configured=bool(SETTINGS.get('PMG_MAPI_KEY')))


def checked_structure(doc,formula,require_verified_nondeprecated=True):
    ident=str(doc['material_id'])
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',ident):raise ValueError('Unsafe material identifier')
    if doc.get('deprecated') is True or (require_verified_nondeprecated and doc.get('deprecated') is not False):raise ValueError('Nondeprecated status not verified')
    structure=Structure.from_dict(doc['structure'])
    if structure.composition.element_composition.reduced_composition!=Composition(formula).reduced_composition:
        raise ValueError('Actual structure composition differs from requested formula')
    if not len(structure) or not np.isfinite(structure.frac_coords).all() or not np.isfinite(structure.lattice.matrix).all() or structure.volume<=0:
        raise ValueError('Invalid source geometry')
    return ident,structure


def export_document(doc,formula,folder,query_provenance,require_verified_nondeprecated=True):
    ident,structure=checked_structure(doc,formula,require_verified_nondeprecated);leaf=folder/ident;leaf.mkdir(exist_ok=False)
    raw=leaf/'source_material_document.json';save(raw,doc)
    cif=leaf/'derived_from_MP.cif'
    # symprec=None: preserve the actual source cell/sites, without refinement.
    CifWriter(structure,symprec=None,significant_figures=12).write_file(cif)
    back=CifParser(cif,occupancy_tolerance=1.0).parse_structures(primitive=False,check_occu=True)[0]
    if back.composition.element_composition!=structure.composition.element_composition or len(back)!=len(structure):raise ValueError('CIF export changed source atom counts/occupancy')
    # Site ordering can change in CIF; require equivalent coordinates/species in the same cell.
    if not np.allclose(back.lattice.matrix,structure.lattice.matrix,atol=1e-8,rtol=0):
        # CIF encodes lengths/angles rather than Cartesian orientation. Fractional
        # coordinates and lattice metric must be preserved under that rotation.
        if not np.allclose(back.lattice.matrix@back.lattice.matrix.T,structure.lattice.matrix@structure.lattice.matrix.T,atol=1e-7,rtol=0):raise ValueError('CIF export changed lattice metric')
    remaining=list(range(len(back)))
    for site in structure:
        matches=[j for j in remaining if back[j].species==site.species and back.lattice.get_distance_and_image(back[j].frac_coords,site.frac_coords)[0]<1e-6]
        if not matches:raise ValueError('CIF export changed actual source fractional sites')
        remaining.remove(matches[0])
    return dict(source='MaterialsProject',source_id=ident,formula_requested=formula,path=cif.relative_to(ROOT).as_posix(),sha256=sha(cif.read_bytes()),
                source_url='https://materialsproject.org/materials/'+ident,
                metadata=dict(source_geometry_kind='upstream_calculated_MP_structure_not_experimental_CIF_or_project_DFT',
                              raw_document_path=raw.relative_to(ROOT).as_posix(),raw_document_sha256=sha(raw.read_bytes()),
                              CIF_is_derived_export=True,CIF_export_symprec=None,source_geometry_roundtrip_verified=True,
                              source_formula=doc.get('formula_pretty'),source_symmetry=doc.get('symmetry'),source_origins=doc.get('origins'),
                              source_deprecated=doc.get('deprecated'),source_nondeprecated_status_verified=doc.get('deprecated') is False,
                              source_database_IDs=doc.get('database_IDs'),source_theoretical_flag=doc.get('theoretical'),
                              source_relaxation_functional_independently_resolved=False,ambient_conditions_verified=False,
                              query_provenance=query_provenance,source_values_are_not_project_DFT_labels=True))


def query_formula(session,key,formula,folder):
    documents={};receipts=[];complete=True
    for number,alias in enumerate(dict.fromkeys([formula,Composition(formula).reduced_formula])):
        skip=0
        for page in range(100):
            params=dict(formula=alias,deprecated='false',license='All',_limit=1000,_skip=skip,_all_fields='false',_fields=FIELDS)
            raw=folder/f'query{number}_page{page:03d}.json';receipt=raw.with_suffix('.receipt.json')
            if raw.exists() and receipt.exists():
                provenance=json.loads(receipt.read_text(encoding='utf-8'))
                if provenance.get('params')!=params or sha(raw.read_bytes())!=provenance.get('sha256'):raise ValueError('Cached MP query identity differs')
                data=json.loads(raw.read_text(encoding='utf-8'))
            else:
                try:response=session.get(ENDPOINT,params=params,headers={'X-API-KEY':key},timeout=45,allow_redirects=False)
                except requests.RequestException:
                    provenance=dict(endpoint=ENDPOINT,params=params,status='network_error',complete=False)
                    save(receipt,provenance);receipts.append(provenance);complete=False;break
                provenance=dict(endpoint=ENDPOINT,params=params,http_status=response.status_code,retrieved_utc=datetime.now(timezone.utc).isoformat())
                if response.status_code!=200 or key.encode() in response.content:
                    provenance.update(status='HTTP_failure_or_credential_reflection',complete=False);save(receipt,provenance);receipts.append(provenance);complete=False;break
                data=response.json()
                if not isinstance(data,dict) or not isinstance(data.get('data'),list):raise ValueError('Unexpected MP response schema')
                raw.write_bytes(response.content);provenance.update(sha256=sha(response.content),bytes=len(response.content),response_path=raw.relative_to(ROOT).as_posix(),API_meta=data.get('meta'))
                save(receipt,provenance)
            receipts.append(provenance);rows=data['data']
            for doc in rows:documents[str(doc['material_id'])]=doc
            skip+=len(rows);total=data.get('meta',{}).get('total_doc')
            if len(rows)<1000 or (total is not None and skip>=int(total)):break
        else:complete=False
    return list(documents.values()),dict(queries_complete=complete,receipts=receipts)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--formula',action='append');parser.add_argument('--api-key-env');parser.add_argument('--credential-config',type=Path);parser.add_argument('--limit',type=int,default=8);args=parser.parse_args()
    if not 1<=args.limit<=64:raise ValueError('Bound the per-formula exports to 1..64')
    key,origin=credential(args.api_key_env,args.credential_config)
    if not key:
        print(json.dumps(dict(status='awaiting_local_credential_configuration',authenticated_queries_attempted=0,structures_retrieved=0,credential_origin=origin)));return
    acquisitions=[]
    with requests.Session() as session:
        session.headers['User-Agent']='SEI-crystal-Level0-readonly/1'
        for formula in args.formula or ['Li2SO3','Li2C2O4']:
            Composition(formula)
            if not re.fullmatch(r'[A-Za-z0-9]+',formula):raise ValueError('Unsafe formula folder')
            folder=ROOT/'inputs/crystal_catalog/materials_project'/formula;folder.mkdir(parents=True,exist_ok=True)
            docs,queries=query_formula(session,key,formula,folder);groups=defaultdict(list);rejected=[];exports=[]
            for doc in docs:
                try:checked_structure(doc,formula)
                except (ValueError,KeyError,TypeError):rejected.append(dict(material_id=str(doc.get('material_id')),reason='invalid_or_mismatched_source_structure'));continue
                groups[str((doc.get('symmetry') or {}).get('number'))].append(doc)
            for group in groups.values():group.sort(key=lambda d:str(d['material_id']))
            validated=sum(len(group) for group in groups.values());selected=[]
            while any(groups.values()) and len(selected)<args.limit:
                for group in sorted(groups):
                    if groups[group] and len(selected)<args.limit:selected.append(groups[group].pop(0))
            for doc in selected:
                leaf=folder/str(doc['material_id']);record=leaf/'source_export_receipt.json'
                if record.exists():
                    row=json.loads(record.read_text(encoding='utf-8'))
                    raw_doc=ROOT/row['metadata']['raw_document_path']
                    if sha((ROOT/row['path']).read_bytes())!=row['sha256'] or sha(raw_doc.read_bytes())!=row['metadata']['raw_document_sha256'] or json.loads(raw_doc.read_text(encoding='utf-8'))!=doc:raise ValueError('Cached MP structure export differs')
                else:
                    if leaf.exists():raise ValueError('Incomplete export requires explicit inspection; not overwritten')
                    row=export_document(doc,formula,folder,queries);save(record,row)
                exports.append(row)
            acquisitions.append(dict(formula=formula,files=exports,retrieved_source_documents=len(docs),validated_composition_documents=validated,rejected_documents=rejected,export_limit=args.limit,query_provenance=queries))
    output=ROOT/'results/crystal_database_v1/materials_project_acquisition_manifest.json'
    save(output,dict(created_utc=datetime.now(timezone.utc).isoformat(),source='MaterialsProject',acquisitions=acquisitions,
                     source_values_are_not_project_DFT_labels=True,query_endpoint=ENDPOINT,credential_included=False,script_sha256=sha(Path(__file__).read_bytes())))
    print(json.dumps(dict(manifest=output.relative_to(ROOT).as_posix(),exported_structures=sum(len(a['files']) for a in acquisitions),queries_complete=all(a['query_provenance']['queries_complete'] for a in acquisitions))))


if __name__=='__main__':main()
