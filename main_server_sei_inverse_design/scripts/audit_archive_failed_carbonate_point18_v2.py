"""Slurm-only forensic archive; a killed relaxation is never a closed result."""
from pathlib import Path
import hashlib,json,os,subprocess,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    package=ROOT/'deployment/carbonate_finite_strain_GPU_v1'
    work=ROOT/'campaigns/carbonate_finite_strain_GPU_v1/point_18/job_195030';relax=work/'relax'
    state=json.loads((work/'status.json').read_text());config=json.loads((package/'manifest.json').read_text())
    observed=json.loads((ROOT/'results/carbonate_point18_terminal_scheduler_receipt.json').read_text())['sacct']
    if state['stage']!='failed_requires_review' or '137' not in state.get('error','') or 'FAILED' not in observed:
        raise ValueError('Expected terminal killed attempt only')
    if (work/'point_result.json').exists() or (relax/'completed.json').exists():raise ValueError('Unexpected completed result; review rather than recover blindly')
    last=None;closed_steps=0;parse_error=None;parameters=None;atominfo=None
    try:
        for _,element in ET.iterparse(relax/'vasprun.xml',events=('end',)):
            if element.tag=='parameters':parameters=element
            elif element.tag=='atominfo':atominfo=element
            elif element.tag=='calculation':last=element;closed_steps+=1
    except ET.ParseError as exc:parse_error=str(exc)
    if last is None or parameters is None or atominfo is None:raise ValueError('No complete raw step for continuation')
    vectors=lambda base,key:np.array([[float(v) for v in row.text.split()] for row in base.findall("varray[@name='"+key+"']/v")])
    nelm=int(parameters.find(".//i[@name='NELM']").text)
    if len(last.findall('scstep'))>=nelm:raise ValueError('Last complete step not SCF-converged')
    nelect=float(parameters.find(".//i[@name='NELECT']").text)
    if nelect!=56:raise ValueError('Wrong charge branch')
    atoms=read(relax/'CONTCAR',format='vasp');initial=read(package/config['points'][18]['POSCAR_file'],format='vasp')
    structure=last.find('structure');cell=vectors(structure.find('crystal'),'basis');frac=vectors(structure,'positions')
    if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or len(atoms)!=12:raise ValueError('Wrong material identity')
    if not np.allclose(atoms.cell.array,cell,atol=1e-7,rtol=0) or not np.allclose(cell,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Fixed strain cell changed')
    _,distance=find_mic(atoms.positions-frac@cell,cell,pbc=True)
    if max(distance)>1e-6:raise ValueError('Last complete XML geometry and restart CONTCAR differ')
    proof=json.loads((work/'provenance.json').read_text())
    if proof['package_manifest_sha256']!=sha(package/'manifest.json'):raise ValueError('Source package changed')
    for name in ['INCAR','KPOINTS']:
        if (relax/name).read_bytes()!=(package/name).read_bytes():raise ValueError('Precision input changed')
    out=ROOT/'results/failed_strain_recovery_point18'/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(parents=True,exist_ok=False)
    selected=[p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py']]
    selected.extend(p for p in relax.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR','CHG'])
    archive=out/'failed_source195030.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for p in selected:z.write(p,p.relative_to(ROOT))
    report=dict(source_job=195030,source_array='194894_18',source_state=state,sacct=observed,
                terminal_signal=9,host_OOM_cause_verified=False,exit137_is_not_specific_OOM_proof=True,
                closed_ionic_steps=closed_steps,truncated_XML_error=parse_error,
                last_closed_energy_eV=float(last.find("energy/i[@name='e_0_energy']").text),
                last_closed_force_eV_A=float(np.linalg.norm(vectors(last,'forces'),axis=1).max()),
                restart_CONTCAR_matches_last_complete_XML_step=True,max_restart_geometry_error_A=float(max(distance)),
                source_CONTCAR_sha256=sha(relax/'CONTCAR'),source_XML_sha256=sha(relax/'vasprun.xml'),
                source_package_manifest_sha256=sha(package/'manifest.json'),source_private_PAW_sha256=proof['PAW_sha256'],
                failed_attempt_admitted=False,continued_DFT_required=True,
                archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),licensed_payload_included=False,
                executed_script_sha256=sha(Path(__file__)))
    (out/'report.json').write_text(json.dumps(report,indent=2));(out/'executed_inspector.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(report))

if __name__=='__main__':main()
