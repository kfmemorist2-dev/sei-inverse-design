"""Build cumulative scientific increment against verified full baseline; no upload secrets."""
from pathlib import Path
from datetime import datetime,timezone
import json,zipfile
ROOT=Path(__file__).resolve().parents[1]
def main():
 cut=datetime(2026,11,8,9,25,16,tzinfo=timezone.utc).timestamp()
 name='increment_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'.zip'
 target=Path('C:/Users/USTC/AppData/Local/Temp')/('sei_'+name)
 skip={'.venv','__pycache__','.git','.pytest_cache','wheelhouse_v100_py39','wheelhouse_v100_py39.zip'}
 files=[p for p in ROOT.rglob('*') if p.is_file() and not skip.intersection(p.relative_to(ROOT).parts) and p.stat().st_mtime>cut]
 with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as z:
  for p in files:z.write(p,p.relative_to(ROOT))
  z.writestr('incremental_base.json',json.dumps(dict(base='checkpoint_20261108T092516Z.zip',base_sha256='703FEE7BA5AEF5B53CA74D8BF6EE764348FA6695532C50FA9754452BEDCF415F',files=[p.relative_to(ROOT).as_posix() for p in files])))
 (ROOT/'results/increment_upload_pending.json').write_text(json.dumps(dict(archive=str(target),name=name)))
 print(json.dumps(dict(files=len(files),bytes=target.stat().st_size)))
if __name__=='__main__':main()
