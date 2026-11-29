"""Archive primary cited methods and public upstream code metadata, not guessed author code."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import requests

ROOT=Path(__file__).resolve().parents[1]

def main():
    dest=ROOT/'references/cited_methods';dest.mkdir(exist_ok=True)
    documents=[
        ('He2017_superionic.html','https://pmc.ncbi.nlm.nih.gov/articles/PMC5482052/'),
        ('deJong2015_elastic.pdf','https://research.tue.nl/files/23077070/sdata20159.pdf'),
        ('Atomsk_polycrystal.html','https://atomsk.univ-lille.fr/doc/en/mode_polycrystal.html'),
        ('SevenNet_README.md','https://raw.githubusercontent.com/MDIL-SNU/SevenNet/main/README.md'),
        ('InterOptimus_README.md','https://raw.githubusercontent.com/HouGroup/InterOptimus/main/README.md')]
    def fetch(item):
        name,url=item
        try:
            response=requests.get(url,timeout=45);response.raise_for_status();payload=response.content
            (dest/name).write_bytes(payload)
            return dict(file=name,url=url,resolved_url=response.url,bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest(),status='retrieved')
        except requests.RequestException as exc:return dict(file=name,url=url,status='unavailable',error=str(exc))
    with ThreadPoolExecutor(max_workers=5) as pool:records=list(pool.map(fetch,documents))
    repositories=[]
    for repository in ['MDIL-SNU/SevenNet','HouGroup/InterOptimus','pierrehirel/atomsk']:
        url='https://api.github.com/repos/'+repository+'/commits'
        try:
            response=requests.get(url,params={'until':'2025-10-29T23:59:59Z','per_page':1},timeout=30);response.raise_for_status()
            commits=response.json()
            if not commits:raise ValueError('No public commit before publication')
            commit=commits[0]
            sha=commit['sha'];record=dict(repository=repository,commit=sha,commit_date=commit['commit']['committer']['date'],
                relation='Historical upstream version at publication cutoff; not proven author-used workflow/version')
            folder=dest/repository.split('/')[-1];folder.mkdir(exist_ok=True)
            (folder/'commit_metadata.json').write_text(json.dumps(commit,indent=2))
            tree=requests.get('https://api.github.com/repos/'+repository+'/git/trees/'+sha,params={'recursive':1},timeout=30)
            tree.raise_for_status();data=tree.json();(folder/'tree.json').write_text(json.dumps(data,indent=2))
            selected=[row['path'] for row in data.get('tree',[]) if row['type']=='blob' and
                (row['path'].lower() in ['readme.md','license','license.md'] or
                 any(key in row['path'].lower() for key in ['elastic','polycrystal','diffus','ase_calculator','calculator.py','npt','neb']))
                and row.get('size',0)<300000][:25]
            source_records=[]
            for path in selected:
                raw='https://raw.githubusercontent.com/'+repository+'/'+sha+'/'+path
                response=requests.get(raw,timeout=30)
                if response.status_code!=200:continue
                target=folder/path;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(response.content)
                source_records.append(dict(path=path,url=raw,sha256=hashlib.sha256(response.content).hexdigest()))
            record['files']=source_records;repositories.append(record)
        except (requests.RequestException,ValueError) as exc:repositories.append(dict(repository=repository,status='unavailable',error=str(exc)))
    report=dict(retrieved_utc=datetime.now(timezone.utc).isoformat(),documents=records,upstream=repositories,
        author_original_DFT_input_deck_acquired=False,author_original_MD_workflow_acquired=False)
    (dest/'manifest.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(dict(documents=[(r['file'],r['status']) for r in records],
        upstream=[(r['repository'],r.get('commit'),len(r.get('files',[]))) for r in repositories]),indent=2))

if __name__=='__main__':main()
