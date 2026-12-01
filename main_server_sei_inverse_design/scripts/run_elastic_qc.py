"""Allocated-node displacement-sensitivity check and tensor analysis."""
from pathlib import Path
import json
import os
import re
import shutil
import sys
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import run,save
from analyze_elastic import read_tensor
sys.path.insert(0,str(ROOT))
from sei import vrh

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    manifest=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    entry=manifest[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    d=ROOT/'campaigns/bulk_pilot_v1'/entry['phase']
    state=json.loads((d/'status.json').read_text())
    if state['stage']!='elastic_complete_requires_tensor_QA':
        save(d/'elastic_QA.json',dict(accepted=False,reason='parent_not_elastic_complete',parent_status=state)); return
    sd=d/'elastic_halfstep'; sd.mkdir(exist_ok=True)
    sd.joinpath('INCAR').write_text(d.joinpath('elastic/INCAR').read_text().replace('POTIM = 0.015','POTIM = 0.0075'))
    shutil.copy2(d/'elastic/KPOINTS',sd/'KPOINTS')
    run(sd,d/'relax/CONTCAR',d/'POTCAR')
    a,b=read_tensor(d/'elastic/OUTCAR'),read_tensor(sd/'OUTCAR')
    asym=max(float(abs(c-c.T).max()) for c in [a,b])
    error=float(np.linalg.norm(a-b)/np.linalg.norm(b))
    # Gamma-only phonons cannot prove full Brillouin-zone stability. Small
    # numerical acoustic negatives are retained separately from soft modes.
    imaginary=[float(x) for x in re.findall(r'f/i=\s*([\d.]+)\s*THz',
        (sd/'OUTCAR').read_text(errors='replace'))]
    aa,bb=(a+a.T)/2,(b+b.T)/2
    try:
        props_a,props_b=vrh(aa),vrh(bb)
        accepted=error<=.05 and asym<=.1
        result=dict(phase=entry['phase'],accepted=accepted,
            tensor_relative_displacement_difference=error,max_asymmetry_GPa=asym,
            Cij_GPa=bb.tolist(),Voigt_order=['xx','yy','zz','yz','xz','xy'],
            properties=props_b,properties_original_displacement=props_a,
            gamma_imaginary_frequencies_THz=imaginary,
            gamma_soft_mode_flag=bool(any(x>.6 for x in imaginary)),
            full_phonon_stability_verified=False,
            validation_scope='elastic_pilot_numerical_checks_only',
            fracture_toughness=None,ionic_conductivity=None,
            training_allowed=False,source_provenance=entry)
    except ValueError as exc:
        result=dict(phase=entry['phase'],accepted=False,error=str(exc),
            Cij_GPa=bb.tolist(),tensor_relative_displacement_difference=error)
    save(d/'elastic_QA.json',result)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
