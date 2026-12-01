#!/usr/bin/env python3
import argparse, hashlib, json
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('--matrix',required=True)
ap.add_argument('--result',required=True)
ap.add_argument('--key',required=True)
ap.add_argument('--raw-dir',required=True)
ap.add_argument('--queue-dir',required=True)
a=ap.parse_args()
mp=Path(a.matrix); data=json.loads(mp.read_text())
res=json.loads(Path(a.result).read_text())
data[a.key]={'status':'completed_frozen_ion_DFT_elastic_pilot','scope':'pilot only; not production elastic validation','results':res['results'],'raw_dir':a.raw_dir,'queue_dir':a.queue_dir}
mp.write_text(json.dumps(data,indent=2)+'\n')
print('matrix_sha256',hashlib.sha256(mp.read_bytes()).hexdigest())
