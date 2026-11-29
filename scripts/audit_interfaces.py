"""Geometric and formal-charge checks before any costly interface DFT."""
from pathlib import Path
import json
import numpy as np
from pymatgen.core import Structure

ROOT=Path(__file__).resolve().parents[1]
OXI={'Li':1,'Ag':1,'F':-1,'S':-2,'O':-2,'N':-3,'C':4,'P':5}

def main():
    rows=[]
    for path in sorted((ROOT/'results/atomistic_interfaces').glob('*/candidate*.cif')):
        s=Structure.from_file(path)
        q=np.array([OXI[x.specie.symbol] for x in s],float)
        normal=np.cross(s.lattice.matrix[0],s.lattice.matrix[1])
        normal/=np.linalg.norm(normal)
        z=s.cart_coords@normal
        c=float(np.dot(s.lattice.matrix[2],normal))
        z=np.mod(z,c); ordered=np.sort(z)
        gaps=np.diff(np.r_[ordered,ordered[0]+c])
        cut=ordered[(int(np.argmax(gaps))+1)%len(ordered)]
        unwrapped=np.mod(z-cut,c)
        area=float(np.linalg.norm(np.cross(s.lattice.matrix[0],s.lattice.matrix[1])))
        dipole=float(q@unwrapped)
        dm=s.distance_matrix; np.fill_diagonal(dm,np.inf)
        neutral=abs(q.sum())<1e-6
        rows.append(dict(path=str(path.relative_to(ROOT)),atoms=len(s),formula=s.composition.formula,
            area_A2=area,formal_charge_e=float(q.sum()),formal_normal_dipole_eA=dipole,
            formal_dipole_density_e_per_A=dipole/area,
            minimum_periodic_distance_A=float(dm.min()),vacuum_gap_A=float(gaps.max()),
            charge_neutral=bool(neutral),
            formal_dipole_flag=bool(abs(dipole/area)>.05),
            status='requires_surface_termination_and_strain_QA_before_DFT',
            note='Formal oxidation charges are a geometry warning, not electronic polarization or DFT charge.'))
    out=ROOT/'results/interface_geometry_audit.json'
    out.write_text(json.dumps(rows,indent=2),encoding='utf-8')
    for r in rows: print(r['path'],r['atoms'],'atoms; Q=',r['formal_charge_e'],
                        'dipole/area=',round(r['formal_dipole_density_e_per_A'],3))

if __name__=='__main__':main()
