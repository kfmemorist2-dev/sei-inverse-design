"""Slurm-only private PAW package for the user's approved dedicated hosts."""
from pathlib import Path
import hashlib
import json
import os
import re
import tarfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    work=ROOT/'runtime/private_PAW_supplement_v1';work.mkdir(mode=0o700,exist_ok=False)
    payload=work/'payload';payload.mkdir(mode=0o700)
    rows={};blocks={}
    with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as source:
        for species in ['Li_sv','S','F','N','O','P','Ag']:
            member=source.extractfile(species+'/POTCAR')
            if member is None:raise ValueError('Missing licensed dataset '+species)
            block=member.read();blocks[species]=block;dest=payload/'potpaw_PBE'/species/'POTCAR'
            dest.parent.mkdir(parents=True);dest.write_bytes(block)
            text=block.decode(errors='replace')
            rows[species]=dict(sha256=sha(dest),ZVAL=float(re.search(r'ZVAL\s*=\s*([\d.]+)',text).group(1)),
                TITEL=re.search(r'TITEL\s*=\s*(.+)',text).group(1).strip())
    for label,order in [('Li_sv_S_F',['Li_sv','S','F']),('Li_sv_N',['Li_sv','N']),('Li_sv_F',['Li_sv','F'])]:
        dest=payload/'combined'/label/'POTCAR';dest.parent.mkdir(parents=True)
        dest.write_bytes(b''.join(blocks[s] for s in order))
    existing=ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101/POTCAR'
    if existing.read_bytes()!=(payload/'combined/Li_sv_S_F/POTCAR').read_bytes():raise ValueError('Combined interface PAW differs')
    manifest=dict(release='PBE54',job_id=os.environ['SLURM_JOB_ID'],species=rows,
        files={str(p.relative_to(payload)):sha(p) for p in payload.rglob('*') if p.is_file()},
        private_user_server_transfer_only=True,licensed_payload_local_or_cloud_export_allowed=False)
    (payload/'manifest.json').write_text(json.dumps(manifest,indent=2))
    archive=work/'private_PAW_supplement_v1.tar.gz'
    with tarfile.open(archive,'w:gz') as output:output.add(payload,arcname='runtime')
    descriptor=dict(stage='ready_for_allocated_transfer',archive=str(archive),archive_bytes=archive.stat().st_size,
        archive_sha256=sha(archive),job_id=os.environ['SLURM_JOB_ID'])
    (ROOT/'reports/private_PAW_supplement_descriptor.json').write_text(json.dumps(descriptor,indent=2))
    (ROOT/'reports/private_PAW_supplement_metadata.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps(descriptor))


if __name__=='__main__':main()
