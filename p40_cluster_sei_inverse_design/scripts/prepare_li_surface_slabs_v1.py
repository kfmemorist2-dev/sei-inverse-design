#!/usr/bin/env python3
"""Generate commensurate bcc Li low-index surface slabs from the completed P40 Li bulk CONTCAR.

Scope: geometry preparation only. This does not create or assert contact stability;
it supplies a traceable precursor for Li-surface/contact DFT.
"""
import argparse, hashlib, json, math, os, shutil
from pathlib import Path
import numpy as np

def read_poscar(path):
    lines=[x.strip() for x in Path(path).read_text().splitlines()]
    scale=float(lines[1])
    cell=np.array([[float(x) for x in lines[i].split()] for i in range(2,5)])
    species=lines[5].split()
    counts=[int(x) for x in lines[6].split()]
    mode=lines[7].lower()
    start=8
    if mode.startswith('s'):
        start=9; mode=lines[8].lower()
    if not mode.startswith('d'):
        raise ValueError('Only direct POSCAR expected')
    coords=[]
    for line in lines[start:start+sum(counts)]:
        coords.append([float(x) for x in line.split()[:3]])
    coords=np.asarray(coords)
    cart=coords @ (cell*scale)
    return cell*scale, species, counts, cart

def dedupe_frac(fracs, tol=1e-10):
    out=[]
    for f in fracs:
        fm=np.mod(f,1.0)
        if all(np.linalg.norm(fm-o)>tol for o in out):
            out.append(fm)
    return np.asarray(out)

def make_slab(cell,cart,hkl,n_layers,vacuum):
    h=np.array(hkl,dtype=float); h/=np.linalg.norm(h)
    # Orthonormal basis with z || surface normal.
    if abs(h[2]) < 0.9:
        e1=np.cross(h,[0,0,1.0])
    else:
        e1=np.cross(h,[0,1.0,0])
    e1/=np.linalg.norm(e1)
    e2=np.cross(h,e1); e2/=np.linalg.norm(e2)
    B=np.vstack([e1,e2,h])
    Binv=np.linalg.inv(B)
    cell_new=cell @ Binv
    cart_new=cart @ Binv
    if np.allclose(hkl,[1,0,0]):
        u,v=np.array([0.,1.,0.]),np.array([0.,0.,1.])
    elif np.allclose(hkl,[1,1,0]):
        u,v=np.array([1.,-1.,0.]),np.array([0.,0.,1.])
    elif np.allclose(hkl,[1,1,1]):
        u,v=np.array([1.,-1.,0.]),np.array([1.,1.,-2.])
    else:
        raise ValueError("unsupported hkl")
    u_new=u @ Binv
    v_new=v @ Binv
    if abs(u_new[2])>1e-8 or abs(v_new[2])>1e-8: raise ValueError('perp vectors not in surface plane')
    if np.linalg.norm(np.cross(u_new,v_new))<1e-8: raise ValueError('degenerate surface cell')
    if np.allclose(hkl,[1,0,0]) or np.allclose(hkl,[1,1,0]):
        rep_u,rep_v,rep_w=2,2,6
    else:
        rep_u,rep_v,rep_w=1,1,6
    A=np.vstack([rep_u*u_new,rep_w*np.linalg.norm(cell[0])*np.array([0.,0.,1.]),rep_v*v_new])
    print("DEBUG", hkl, "A=", A.tolist(), "det=", np.linalg.det(A))
    inv=np.linalg.inv(A)
    fr=[]
    for ti in range(-20,21):
        for tj in range(-20,21):
            for tk in range(-20,21):
                shift=np.array([ti,tj,tk]) @ cell_new
                for p in cart_new:
                    q=(p+shift) @ inv
                    if np.all(q>=-1e-7) and np.all(q<1.0+1e-7):
                        fr.append(np.mod(q,1.0))
    fr=dedupe_frac(fr, tol=1e-8)
    print("DEBUG", hkl, "fr=", fr.shape, "zs=", sorted(set(np.round(fr[:,2],6))))
    zs=fr[:,2]
    order=np.argsort(zs)
    fr=fr[order]
    z=fr[:,2]
    unique=[]
    for val in z:
        if not unique or abs(val-unique[-1])>1e-4: unique.append(val)
    if len(unique)<n_layers: raise ValueError(f'only {len(unique)} layers')
    cut=(unique[n_layers-1]+unique[n_layers])/2.0 if len(unique)>n_layers else unique[-1]+0.01
    if cut <= unique[-1]:
        cut=unique[-1]+1e-6
    keep=z<cut+1e-7
    fr=fr[keep]
    zmin=fr[:,2].min(); zmax=fr[:,2].max()
    thickness=(zmax-zmin)*A[1,2]
    newA=A.copy(); newA[1]=np.array([0.,0.,thickness+vacuum])
    fr[:,2]-=zmin
    return newA,fr,thickness,len(unique),len(fr)

def write_poscar(path,cell,species,counts,fracs,fix_layers):
    lines=[f'Li slab {Path(path).parent.name}', '1.0']
    for row in cell: lines.append(' '.join(f'{x:.12f}' for x in row))
    lines.append('Li'); lines.append(str(len(fracs))); lines.append('Selective dynamics'); lines.append('Direct')
    zs=fracs[:,2]; zvals=[]
    for z in zs:
        if not zvals or abs(z-zvals[-1])>1e-4: zvals.append(z)
    fixed_z=set(zvals[:fix_layers])
    for f in fracs:
        flag='T T T' if any(abs(f[2]-z)<1e-4 for z in fixed_z) else 'F F F'
        lines.append(' '.join(f'{x:.12f}' for x in f)+' '+flag)
    path.write_text('\n'.join(lines)+'\n')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--bulk-poscar',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--potcar',required=True)
    ap.add_argument('--vacuum',type=float,default=15.0)
    ap.add_argument('--layers',type=int,default=3)
    args=ap.parse_args()
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    cell,species,counts,cart=read_poscar(args.bulk_poscar)
    meta={'source_bulk_poscar':str(args.bulk_poscar),'source_sha256':hashlib.sha256(Path(args.bulk_poscar).read_bytes()).hexdigest(),'bulk_cell':cell.tolist(),'slabs':{}}
    for name,hkl in [('Li_100',[1,0,0]),('Li_110',[1,1,0]),('Li_111',[1,1,1])]:
        d=out/name; d.mkdir(exist_ok=True)
        A,fr,thickness,nperiod_layers,natoms=make_slab(cell,cart,hkl,args.layers,args.vacuum)
        write_poscar(d/'POSCAR',A,['Li'],[len(fr)],fr,fix_layers=2)
        shutil.copyfile(args.potcar,d/'POTCAR')
        (d/'INCAR').write_text('''ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
ENCUT = 700.0
GGA = Pe
IBRION = 2
ISIF = 2
ISMEAR = 1
ISPIN = 1
ISYM = 0
KPAR = 1
LASPH = True
LCHARG = False
LORBIT = 11
LREAL = False
LWAVE = False
NCORE = 1
NELM = 180
NPAR = 1
NSW = 0
PREC = Accurate
SIGMA = 0.20
''')
        (d/'KPOINTS').write_text('Automatic kpoint scheme\n0\nGamma\n5 5 1\n0 0 0\n')
        meta['slabs'][name]={'hkl':hkl,'natoms':len(fr),'layers_in_periodic_parent':nperiod_layers,'slab_thickness_A':thickness,'vacuum_A':args.vacuum,'POSCAR_sha256':hashlib.sha256((d/'POSCAR').read_bytes()).hexdigest()}
    (out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
