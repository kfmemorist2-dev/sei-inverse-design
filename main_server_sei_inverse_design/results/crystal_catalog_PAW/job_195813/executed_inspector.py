"""Slurm metadata-only PAW inventory; never export licensed PAW contents."""
from pathlib import Path
import hashlib,json,os,re,tarfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def main():
    job=os.environ.get('SLURM_JOB_ID')
    if not job:raise RuntimeError('Slurm allocation required')
    source=Path('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz')
    rows=[]
    missing=[]
    with tarfile.open(source,'r:gz') as archive:
        for name in ['Ag', 'Al', 'Bi', 'Br', 'C', 'Cl', 'Cu', 'F', 'H', 'I', 'Li_sv', 'Mg', 'N', 'O', 'P', 'S', 'Sn', 'Zn']:
            try:
                member=archive.extractfile(name+'/POTCAR')
            except KeyError:
                missing.append(name)
                continue
            if member is None:
                missing.append(name)
                continue
            data=member.read();text=data.decode('utf-8',errors='replace')
            rows.append(dict(species=name,sha256=hashlib.sha256(data).hexdigest(),
                             TITEL=re.search(r'TITEL\s*=\s*(.+)',text).group(1).strip(),
                             ENMAX_eV=float(re.search(r'ENMAX\s*=\s*([\d.]+)',text).group(1)),
                             ZVAL=float(re.search(r'ZVAL\s*=\s*([\d.]+)',text).group(1))))
    out=ROOT/'results/crystal_catalog_PAW'/('job_'+job);out.mkdir(parents=True,exist_ok=False)
    result=dict(Slurm_job=job,scientific_DFT_performed=False,source_archive=str(source),PAW_metadata=rows,missing_datasets=missing,
                PAW_contents_exported=False,executed_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (out/'report.json').write_text(json.dumps(result,indent=2));(out/'executed_inspector.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(result))


if __name__=='__main__':main()
