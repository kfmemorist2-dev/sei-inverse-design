"""Preserve primary open-access method PDFs; reject HTML download interstitials."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import requests
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]


def main():
    dest=ROOT/'references/cited_methods'
    documents=[
        ('deJong2015_elastic_author.pdf','10.1038/sdata.2015.9',
         'https://ceder.berkeley.edu/publications/2015_Jong_Materials_Project_Elastic_Properties.pdf'),
        ('He2017_superionic_SI.pdf','10.1038/ncomms15893',
         'https://static-content.springer.com/esm/art%3A10.1038%2Fncomms15893/MediaObjects/41467_2017_BFncomms15893_MOESM168_ESM.pdf')]
    rows=[]
    for name,doi,url in documents:
        row=dict(file=name,doi=doi,url=url)
        try:
            response=requests.get(url,timeout=45);response.raise_for_status()
            payload=response.content
            if not payload.startswith(b'%PDF-'):raise ValueError('Download is not a PDF')
            path=dest/name
            if path.exists() and path.read_bytes()!=payload:raise ValueError('Existing scientific source differs; preserve both versions')
            path.write_bytes(payload)
            pdf=PdfReader(path)
            text='\n'.join(f'\n--- PDF page {i+1} ---\n'+(p.extract_text() or '') for i,p in enumerate(pdf.pages))
            path.with_suffix('.txt').write_text(text,encoding='utf-8')
            row.update(status='valid_PDF_and_text',bytes=len(payload),pages=len(pdf.pages),
                sha256=hashlib.sha256(payload).hexdigest(),resolved_url=response.url)
        except (requests.RequestException,ValueError) as exc:
            row.update(status='not_acquired',error=str(exc))
        rows.append(row)
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),documents=rows,
        author_original_input_or_workflow_acquired=False)
    (dest/'method_evidence_20261105.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
