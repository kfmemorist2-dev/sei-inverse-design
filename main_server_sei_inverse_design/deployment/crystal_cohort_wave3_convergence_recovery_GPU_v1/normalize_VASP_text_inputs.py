"""Recorded CRLF-to-LF conversion of task-local text inputs; never alter PAWs."""
from pathlib import Path
import hashlib
import json
import math


def normalize_vasp_text_inputs(folder):
    folder=Path(folder);records={}
    for name in ['POSCAR','INCAR','KPOINTS']:
        path=folder/name;before=path.read_bytes();after=before.replace(b'\r\n',b'\n')
        if b'\r' in after or after.startswith(b'\xef\xbb\xbf'):
            raise ValueError('Unsupported control character/BOM in '+name)
        if name=='POSCAR':
            fields=after.splitlines()[1].split()
            if len(fields) not in [1,3] or not all(math.isfinite(float(x)) for x in fields):
                raise ValueError('Invalid POSCAR scaling line')
        if after!=before:path.write_bytes(after)
        records[name]=dict(source_sha256=hashlib.sha256(before).hexdigest(),
            executed_sha256=hashlib.sha256(after).hexdigest(),CRLF_converted=before!=after)
    report=dict(conversion='CRLF_to_LF_only',numeric_text_and_geometry_unchanged=True,files=records,
        POTCAR_touched=False)
    (folder/'input_text_encoding.json').write_text(json.dumps(report,indent=2))
    return report
