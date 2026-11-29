"""Freeze 24 independent DFT strains after the terminal native-memory failure."""
from pathlib import Path
import hashlib
import json
import shutil
import sys
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Poscar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from finite_strain_DFT_contract import states


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T180709Z.json').read_text())
    source=next(r for r in catalog['archives'] if r['phase']=='gamma_Li3PO4' and r.get('kind')=='polymorph_GPU_continuation_completed_stages')
    archive=ROOT/'results/server_bundles'/source['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=source['sha256'] or not source['terminal_failure_raw_retained']:raise ValueError('Terminal failure raw not preserved')
    prefix='campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/'
    quality=json.loads((ROOT/'results/gamma_phosphate_strict_GPU_geometry_v1/analysis.json').read_text())
    if not quality['strict_parent_geometry_gate_accepted']:raise ValueError('Strict source geometry not admitted')
    with zipfile.ZipFile(archive) as z:
        status=json.loads(z.read(prefix+'status.json'))
        if status['stage']!='failed_requires_review' or b'Could not allocate wavefunction' not in z.read(prefix+'elastic0/OUTCAR'):raise ValueError('Not the diagnosed terminal memory failure')
        payload=z.read(prefix+'relax2/CONTCAR');incar=Incar.from_str(z.read(prefix+'relax2/INCAR').decode());mesh=z.read(prefix+'relax2/KPOINTS')
    if hashlib.sha256(payload).hexdigest()!=quality['stages'][-1]['CONTCAR_sha256']:raise ValueError('Audited parent changed')
    parent=Structure.from_str(payload.decode(),fmt='poscar')
    if len(parent)!=32 or incar['ENCUT']!=1050:raise ValueError('Unexpected parent or precision')
    parent_source=quality['parent_archive'];p=ROOT/'results/server_bundles'/parent_source['file']
    if hashlib.sha256(p.read_bytes()).hexdigest()!=parent_source['sha256']:raise ValueError('PAW metadata source differs')
    with zipfile.ZipFile(p) as z:paw=json.loads(z.read('campaigns/polymorph_GPU_LF_v2/gamma_Li3PO4/paw_metadata.json'))
    out=ROOT/'deployment/gamma_phosphate_finite_strain_GPU_v1';out.mkdir(exist_ok=False)
    (out/'parent_POSCAR').write_bytes(payload);(out/'KPOINTS').write_bytes(mesh)
    for key in ['NFREE','LEPSILON','LCALCEPS']:
        if key in incar:del incar[key]
    incar.update(IBRION=2,ISIF=2,NSW=200,POTIM=.2,EDIFF=1e-8,EDIFFG=-.003,NELECT=152,NCORE=1,NPAR=1,KPAR=1)
    incar.write_file(out/'INCAR')
    points=states()
    for point in points:
        s=parent.copy();s.lattice=parent.lattice.matrix@np.asarray(point['deformation_gradient']).T
        name=f"point_{point['index']:02d}_POSCAR";Poscar(s).write_file(out/name);point['POSCAR_file']=name
    for name in ['sei.py','scripts/finite_strain_DFT_contract.py','scripts/run_bulk_pilot.py','scripts/normalize_VASP_text_inputs.py']:
        shutil.copy2(ROOT/name,out/Path(name).name)
    for path in out.iterdir():
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    config=dict(case='gamma_phosphate_finite_strain_GPU_v1',phase='gamma_Li3PO4',atoms=32,charge_e=0,NELECT=152,
        method='24_relaxed_ion_Green_Lagrange_strains_and_second_Piola_stress',
        baseline_archive=source,baseline_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),
        native_failure_job=194844,native_failure_repeated=False,ENCUT_eV=1050,kmesh=[8,7,4],
        private_PAW_source='campaigns/polymorph_GPU_LF_v2/gamma_Li3PO4/POTCAR',expected_PAW_metadata=paw,
        required_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
        points=points,force_limit_eV_A=.005,tensor_relative_range_limit=.05,tensor_asymmetry_limit_GPa=.1,B_G_range_limit=.15,
        literature_method='de_Jong_2015_additional_related_method_not_author_original_code',
        native_IBRION6_method_replaced_in_this_new_branch=True,lowered_ENCUT_or_kmesh=False,
        already_closed_parent_relaxations_repeated=False,production_MD_admitted=False,training_admitted=False,
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2,allow_nan=False))
    print('Frozen 24 independent GPU strain inputs; no native retry or precision reduction.')


if __name__=='__main__':main()
