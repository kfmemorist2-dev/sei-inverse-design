"""Read relaxed-ion VASP elastic tensors with explicit unit/order conversion."""
import argparse
import json
from pathlib import Path
import re
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import vrh

def read_tensor(path):
    text=Path(path).read_text(errors='replace')
    # Header and table separator can produce an empty first match; use rows
    # after the final TOTAL block, identified by explicit Voigt labels.
    tail=text.rsplit('TOTAL ELASTIC MODULI (kBar)',1)
    if len(tail)!=2: raise ValueError('No relaxed-ion TOTAL elastic tensor')
    rows=re.findall(r'^[ \t]*(XX|YY|ZZ|XY|YZ|ZX)[ \t]+([^\r\n]+)$',tail[1],re.M)
    vals={label:[float(x) for x in numbers.split()] for label,numbers in rows[:6]}
    old=['XX','YY','ZZ','XY','YZ','ZX']
    if set(vals)!=set(old) or any(len(v)!=6 for v in vals.values()):
        raise ValueError('Incomplete elastic tensor')
    c=np.asarray([vals[k] for k in old])*.1  # kbar -> GPa
    order=[0,1,2,4,5,3]  # engineering order xx yy zz yz xz xy
    return c[np.ix_(order,order)]

def main():
    p=argparse.ArgumentParser(); p.add_argument('--outcar',type=Path,required=True)
    p.add_argument('--phase',required=True); p.add_argument('--output',type=Path,required=True)
    args=p.parse_args(); c=read_tensor(args.outcar)
    asym=float(np.max(abs(c-c.T)))
    if asym>.1: raise ValueError(f'Tensor asymmetry {asym} GPa exceeds pilot tolerance')
    c=(c+c.T)/2
    result=dict(phase=args.phase,method='independent_VASP_PBE_PAW54_relaxed_ion_finite_difference',
        source_OUTCAR=str(args.outcar),Cij_GPa=c.tolist(),Voigt_order=['xx','yy','zz','yz','xz','xy'],
        max_tensor_asymmetry_GPa=asym,properties=vrh(c),
        status='provisional_requires_displacement_and_further_physical_validation',
        independent_DFT=True,fracture_toughness=None,ionic_transport=None,
        training_allowed=False)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result['properties'],indent=2))

if __name__=='__main__': main()
