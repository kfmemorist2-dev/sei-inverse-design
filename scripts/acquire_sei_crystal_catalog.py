"""Resumable, bounded Level-0 COD acquisition; no property labels or DFT launch."""
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import hashlib
import json
import shutil
import requests
from pymatgen.core import Composition

ROOT = Path(__file__).resolve().parents[1]
BASE = 'https://cod.psdi.ac.uk'
GROUPS = {
    'A_lithium_inorganic': 'LiF Li2O Li2CO3 LiOH Li2S Li3N Li3P LiCl LiBr LiI Li2SO3 Li2SO4 Li3PO4 Li2C2O4'.split(),
    'B_functional_candidate': 'Ag2S AgF Ag2O ZnS ZnF2 ZnO SnS SnS2 SnO2 SnF2 MgF2 MgO MgS AlF3 Al2O3 AlN Bi2S3 BiF3 Bi2O3 Cu2S CuS CuF2'.split(),
}


def targets():
    return [dict(formula=f, category=g, priority=0 if f in ['LiF','Li2S','Li3N','Li2O','Li2CO3','Li3PO4','Ag2S','AgF'] else 1,
                 Li_transport_scope='bulk_defect_or_interstitial' if 'Li' in Composition(f).get_el_amt_dict() else 'requires_lithiated_or_interface_model')
            for g, formulas in GROUPS.items() for f in formulas]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def acquire(target, limit):
    formula = target['formula']; folder = ROOT/'inputs/crystal_catalog/cod'/formula
    folder.mkdir(parents=True, exist_ok=True)
    query = folder/'query.json'; evidence = folder/'query_receipt.json'
    old = ROOT/'inputs/cod'/f'{formula}_query.json'
    params = dict(formula=Composition(formula).hill_formula, format='json')
    try:
        if not query.exists():
            if old.exists():
                shutil.copyfile(old, query)
                origin = dict(kind='preserved_legacy_query', path=old.relative_to(ROOT).as_posix(), retrieval_time_unknown=True)
            else:
                response = requests.get(BASE+'/result', params=params, timeout=(12,35))
                response.raise_for_status(); rows = response.json()
                if not isinstance(rows,list): raise ValueError('COD response is not a list')
                query.write_bytes(response.content)
                origin = dict(kind='live_API', url=response.url, retrieved_utc=datetime.now(timezone.utc).isoformat())
            evidence.write_text(json.dumps(dict(params=params, sha256=sha(query.read_bytes()), **origin),indent=2))
        rows = json.loads(query.read_text(encoding='utf-8'))
        receipt = json.loads(evidence.read_text())
        if sha(query.read_bytes()) != receipt['sha256']: raise ValueError('Cached query changed')
        reduced=Composition(formula).reduced_composition.hill_formula
        if reduced!=params['formula']:
            alternate=folder/'query_reduced.json';alternate_receipt=folder/'query_reduced_receipt.json'
            if not alternate.exists():
                response=requests.get(BASE+'/result',params=dict(formula=reduced,format='json'),timeout=(12,35))
                response.raise_for_status();extra=response.json()
                if not isinstance(extra,list):raise ValueError('Reduced-formula response is not a list')
                alternate.write_bytes(response.content)
                alternate_receipt.write_text(json.dumps(dict(url=response.url,sha256=sha(response.content),retrieved_utc=datetime.now(timezone.utc).isoformat()),indent=2))
            extra=json.loads(alternate.read_text());extra_receipt=json.loads(alternate_receipt.read_text())
            if sha(alternate.read_bytes())!=extra_receipt['sha256']:raise ValueError('Reduced-formula cache changed')
            rows=list({str(row['file']):row for row in rows+extra}.values())
            receipt=dict(receipt,additional_reduced_formula_query=extra_receipt)
        # Round-robin space groups; all unselected metadata are still retained.
        buckets = {}
        for row in sorted(rows,key=lambda r:str(r['file'])):
            buckets.setdefault(str(row.get('sgNumber')),[]).append(row)
        selected = []
        while buckets and len(selected)<limit:
            for sg in list(buckets):
                if len(selected)>=limit: break
                selected.append(buckets[sg].pop(0))
                if not buckets[sg]: del buckets[sg]
        files = []; failures = []
        for row in selected:
            ident = str(row['file'])
            if not ident.isdigit(): raise ValueError('Invalid COD identifier')
            path=folder/(ident+'.cif'); legacy=ROOT/'inputs/cod'/(ident+'.cif')
            try:
                if not path.exists():
                    if legacy.exists(): shutil.copyfile(legacy,path)
                    else:
                        response=requests.get(f'{BASE}/{ident}.cif',timeout=(12,30))
                        response.raise_for_status()
                        if b'data_' not in response.content[:8192] or b'<html' in response.content[:8192].lower():
                            raise ValueError('Response is not a CIF')
                        path.write_bytes(response.content)
                files.append(dict(source='COD', source_id=ident, formula_requested=formula,
                                  path=path.relative_to(ROOT).as_posix(), sha256=sha(path.read_bytes()),
                                  source_url=f'{BASE}/{ident}.cif', metadata=row))
            except (requests.RequestException,ValueError) as exc:
                failures.append(dict(source_id=ident,error=str(exc)))
        return dict(**target, query=receipt, metadata_records=len(rows), selected_count=len(selected),
                    download_cap=limit, selection='space_group_round_robin_then_COD_id', files=files, failures=failures,
                    all_query_CIFs_downloaded=len(files)==len(rows), DFT_submitted=False)
    except (requests.RequestException,ValueError) as exc:
        return dict(**target, error=str(exc), files=[], DFT_submitted=False)


def main():
    p=argparse.ArgumentParser();p.add_argument('--max-per-formula',type=int,default=8);p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if not 1<=args.max_per_formula<=100 or not 1<=args.workers<=4: raise ValueError('Bounded acquisition required')
    out=ROOT/'results/crystal_database_v1';out.mkdir(parents=True,exist_ok=True)
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),targets=targets(),acquisitions=[],
                alloy_families=['Li-Ag','Li-Zn','Li-Sn','Li-Mg','Li-Al','Li-Bi'],
                organic_separate_classes=['LEDC','LMC','lithium_alkyl_carbonates','lithium_carboxylates','polycarbonates_polyethers','other_oligomers'],
                scope='COD Level-0 collection; bounded CIF subset, all returned metadata retained. Not exhaustive polymorph coverage or DFT properties.')
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(acquire,t,args.max_per_formula):t['formula'] for t in report['targets']}
        for future in as_completed(futures):
            row=future.result();report['acquisitions'].append(row)
            temp=out/'acquisition_manifest.json.tmp';temp.write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8');temp.replace(out/'acquisition_manifest.json')
            print(row['formula'],len(row['files']),'CIFs',row.get('metadata_records','query_failed'),flush=True)
    print('COD acquisition finished; no scientific compute submitted.',flush=True)


if __name__=='__main__':main()
