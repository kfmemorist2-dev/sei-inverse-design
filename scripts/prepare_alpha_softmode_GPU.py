"""Freeze a symmetric energy/force scan of the actual alpha-Li3N unstable mode."""
from pathlib import Path
import hashlib
import io
import json
import re
import shutil
import zipfile
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar
ROOT=Path(__file__).resolve().parents[1]

def main():
    evidence=json.loads((ROOT/'results/alpha_Li3N_strict_GPU_native_raw_audit_v1/analysis.json').read_text())
    source=evidence['source_archive'];path=ROOT/'results/server_bundles'/source['file']
    if hashlib.sha256(path.read_bytes()).hexdigest()!=source['sha256']:raise ValueError('Raw source changed')
    prefix='campaigns/bulk_seed_relax_continuation_v1/Li3N/job_194875/'
    with zipfile.ZipFile(path) as z:
        text=z.read(prefix+'elastic1/OUTCAR').decode(errors='replace')
        payload=z.read(prefix+'relax2/CONTCAR');parent=read(io.StringIO(payload.decode()),format='vasp')
        incar=Incar.from_str(z.read(prefix+'relax2/INCAR').decode());mesh=z.read(prefix+'relax2/KPOINTS')
        modes=[]
        for m in re.finditer(r'^\s*(\d+)\s+f/i=\s*([\d.]+)\s*THz[^\n]*\n\s*X[^\n]*\n',text,re.M):
            rows=[line.split() for line in text[m.end():].splitlines()[:len(parent)]]
            if any(len(row)!=6 for row in rows):raise ValueError('Malformed eigenvector')
            data=np.array(rows,float);modes.append((float(m.group(2)),int(m.group(1)),data))
        frequency,index,data=max(modes,key=lambda x:x[0])
        if frequency<.6 or not np.allclose(data[:,:3],parent.positions,atol=1e-5,rtol=0):raise ValueError('Not the audited unstable parent mode')
        vector=data[:,3:]
        moving=np.where(np.linalg.norm(vector,axis=1)>1e-5)[0]
        if list(moving)!=[1,2] or any(parent.get_chemical_symbols()[i]!='Li' for i in moving):raise ValueError('Unexpected mode; mass conversion requires review')
        # Only two identical-mass Li atoms move oppositely. Mass weighting therefore
        # rescales the vector globally; max-atom displacement defines the scan.
        direction=vector/np.linalg.norm(vector,axis=1).max()
        if np.linalg.norm(direction.sum(axis=0))>1e-7:raise ValueError('Expected opposite displacements')
    out=ROOT/'deployment/alpha_Li3N_softmode_GPU_v1';out.mkdir(exist_ok=False)
    (out/'parent_POSCAR').write_bytes(payload);(out/'KPOINTS').write_bytes(mesh)
    for key in ['NFREE','LEPSILON','LCALCEPS']:
        if key in incar:del incar[key]
    incar.update(IBRION=-1,NSW=0,ISIF=2,ISYM=0,EDIFF=1e-9,NELECT=14,NCORE=1,NPAR=1,KPAR=1)
    incar.write_file(out/'INCAR');points=[]
    for i,amplitude in enumerate([0.,-.01,.01,-.03,.03]):
        atoms=parent.copy();atoms.positions+=amplitude*direction
        name=f'point_{i:02d}_POSCAR';write(out/name,atoms,format='vasp',direct=True,sort=False,vasp5=True)
        points.append(dict(index=i,max_atom_displacement_signed_A=amplitude,POSCAR_file=name))
    for name in ['scripts/run_bulk_pilot.py','scripts/normalize_VASP_text_inputs.py']:shutil.copy2(ROOT/name,out/Path(name).name)
    for p in out.iterdir():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    config=dict(case=out.name,phase='alpha_Li3N',atoms=4,NELECT=14,charge_e=0,source_archive=source,
        source_mode_index=index,imaginary_frequency_THz=frequency,direction_max_atom_normalized=direction.tolist(),
        source_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),ENCUT_eV=incar['ENCUT'],
        private_PAW_source='campaigns/bulk_pilot_v1/Li3N/POTCAR',
        expected_PAW_metadata=json.loads((ROOT/'results/server_snapshots/Li3N/paw_metadata.json').read_text()),
        required_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
        points=points,interpretation='Fixed-cell scalar PBE energy/force diagnostic along actual two-Li buckling mode. Not a relaxed new phase or full phonon stability.',
        production_MD_admitted=False,files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    print(json.dumps(dict(package=out.name,frequency_THz=frequency,ENCUT_eV=incar['ENCUT'],points=points)))

if __name__=='__main__':main()
