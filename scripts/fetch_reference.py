"""Download public reference assets and retain provenance (no credentials)."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urljoin
import hashlib
import json
import requests
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]

class Extractor(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts, self.links = [], []
    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == 'a' and 'href' in attrs:
            self.links.append(attrs['href'])
        if tag in ('p', 'h1', 'h2', 'h3', 'li', 'tr'):
            self.parts.append('\n')
    def handle_data(self, data):
        self.parts.append(data)

def main():
    dest = ROOT / 'references'
    dest.mkdir(parents=True, exist_ok=True)
    manifest = []
    def checkpoint():
        (dest / 'download_manifest.json').write_text(json.dumps(
            dict(checked_at_utc=datetime.now(timezone.utc).isoformat(), files=manifest),
            indent=2), encoding='utf-8')
    for name, doi in [('nature_ag_sei', 's41586-025-09675-8'), ('correction', 's41586-026-10945-2')]:
        url = f'https://www.nature.com/articles/{doi}'
        target = dest / f'{name}.html'
        if target.exists():
            content = target.read_bytes()
        else:
            r = requests.get(url, timeout=(15, 30))
            r.raise_for_status()
            content = r.content
            target.write_bytes(content)
        p = Extractor()
        p.feed(content.decode('utf-8'))
        (dest / f'{name}.txt').write_text(''.join(p.parts), encoding='utf-8')
        manifest.append(dict(file=f'{name}.html', url=url, sha256=hashlib.sha256(content).hexdigest()))
        checkpoint()
        assets = sorted({urljoin(url, a) for a in p.links if '/MediaObjects/' in a and 'MOESM' in a})
        for a in assets:
            filename = a.rsplit('/', 1)[-1]
            target = dest / filename
            if target.exists():
                payload = target.read_bytes()
                manifest.append(dict(file=filename, url=a, bytes=len(payload),
                    sha256=hashlib.sha256(payload).hexdigest(), status='downloaded'))
                checkpoint()
                continue
            # First-stage analysis requires the SI and Fig.1 only; other source
            # assets remain discoverable without forcing multi-GB downloads.
            if not any(k in filename for k in ['MOESM1_', 'MOESM2_']):
                manifest.append(dict(url=a, status='available_not_downloaded_this_stage'))
                checkpoint()
                continue
            try:
                asset = requests.get(a, timeout=(15, 30))
                asset.raise_for_status()
                (dest / filename).write_bytes(asset.content)
                manifest.append(dict(file=filename, url=a, bytes=len(asset.content), sha256=hashlib.sha256(asset.content).hexdigest()))
                print(filename, len(asset.content))
            except requests.RequestException as exc:
                manifest.append(dict(url=a, error=str(exc)))
            checkpoint()

if __name__ == '__main__':
    main()
