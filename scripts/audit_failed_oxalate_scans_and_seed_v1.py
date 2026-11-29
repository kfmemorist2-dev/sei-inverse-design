"""Audit only closed static scans; the interrupted CONTCAR is a restart seed, not a parent."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,io,json,tempfile,zipfile
import xml.etree.ElementTree as ET
from collections import Counter
import numpy as np
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from audit_LiCl_charged_seed_static_v1 import stage_bytes
from audit_LiF_symmetry_generator_outputs import static_raw
from crystal_level1_contract import gamma_mesh,static_difference
from crystal_anion_contract import screen_oxalate_motif
from recorded_input_encoding_contract import require_recorded_LF_input
ROOT=Path(__file__).resolve().parents[1]
def sha(payload):return hashlib.sha256(payload).hexdigest()

def audit():
    receipt_path=ROOT/'results/failed_Level1_raw_evidence/Li2C2O4_MP1190287_job195048/collection_receipt.json'
    receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file']
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256'] or not receipt['source_failed'] or receipt['licensed_payload_included']:raise ValueError('Failed-source evidence binding differs')
    package=ROOT/'deployment/oxalate_level1_GPU_v1';config=json.loads((package/'manifest.json').read_bytes());entry=config['materials'][0]
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Original frozen input/helper differs')
    source_atoms=read(package/entry['POSCAR'],format='vasp');counts=Counter(source_atoms.get_chemical_symbols())
    signature=[dict(atomspertype=counts[e],element=e,valence=p['ZVAL'],pseudopotential=p['TITEL']) for e,p in zip(entry['species_order'],entry['PAW_metadata'])]
    prefix='campaigns/crystal_level1_GPU_v1/Li2C2O4_MP1190287/job_195048/';checks=[];actual={}
    with zipfile.ZipFile(archive) as z:
        proof=json.loads(z.read('source_scheduler_sacct_proof.json'))
        if proof['source_record']['JobIDRaw']!='195048' or proof['source_record']['State']!='FAILED':raise ValueError('Not the confirmed failed allocation')
        state=json.loads(z.read(prefix+'status.json'));partial=json.loads(z.read(prefix+'partial_result.json'))
        if state['source']!=entry or state['Slurm_job']!='195048' or state['package_manifest_sha256']!=sha((package/'manifest.json').read_bytes()) or state['CPU_scientific_fallback'] or state['stage']!='failed_requires_review':raise ValueError('Failed execution identity differs')
        if z.read(prefix+'executed_driver.py')!=(package/'run_crystal_cohort_level1_GPU_v1.py').read_bytes():raise ValueError('Original executed driver differs')
        if len(partial['points'])!=6 or len({p['label'] for p in partial['points']})!=6:raise ValueError('Expected unique six closed source scans')
        for saved in partial['points']:
            label=saved['label'];stage=prefix+label+'/'
            with tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['INCAR','KPOINTS','POSCAR']:(leaf/name).write_bytes(z.read(stage+name))
                frozen=(package/entry['POSCAR']).read_bytes();executed=(leaf/'POSCAR').read_bytes()
                if executed!=frozen:require_recorded_LF_input('POSCAR',frozen,executed,config['files'][entry['POSCAR']],json.loads(z.read(stage+'input_text_encoding.json')))
                q=static_raw(stage_bytes(z,stage),leaf,dict(ENCUT_eV=saved['ENCUT_eV'],kmesh=saved['kmesh'],atoms=16,NELECT=76,charge_e=0),signature)
                backend=json.loads(z.read(stage+'GPU_backend.json'))
                if backend['Slurm_job_id']!='195048' or backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual source GPU backend differs')
                inc=Incar.from_file(leaf/'INCAR')
                expected=dict(GGA='Pe',ISPIN=1,ISYM=2,ISIF=2,ISMEAR=0,SIGMA=.05,NELM=160,EDIFF=1e-8,POTIM=.2,EDIFFG=-.003,PREC='Accurate',ALGO='Normal',LREAL=False,LASPH=True,ADDGRID=True)
                if any(inc[k]!=v for k,v in expected.items()):raise ValueError('Actual original source static protocol differs')
                tree=ET.fromstring(z.read(stage+'vasprun.xml'))
                stress=np.array([[float(v) for v in row.text.split()] for row in tree.findall('calculation')[-1].findall("varray[@name='stress']/v")])*.1
                force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
                if q['XML_sha256']!=saved['XML_sha256'] or sha(z.read(stage+'CONTCAR'))!=saved['CONTCAR_sha256'] or abs(q['energy_eV']-saved['energy_eV'])>1e-10 or abs(force-saved['max_force_eV_A'])>1e-10 or not np.allclose(stress,saved['stress_GPa'],atol=1e-10,rtol=0):raise ValueError('Actual closed source output/derivatives differ')
                actual[label]=dict(energy_eV=q['energy_eV'],stress_GPa=stress.tolist(),max_force_eV_A=force)
                checks.append(dict(label=label,ENCUT_eV=saved['ENCUT_eV'],kmesh=saved['kmesh'],XML_sha256=q['XML_sha256'],CONTCAR_sha256=saved['CONTCAR_sha256'],actual_neutral_NELECT=76,actual_XML_PAW_signature=signature,normal_GPU_termination_verified=True,all_SCF_steps_verified=True))
        cuts=[p for p in partial['points'] if p['label'].startswith('cut')];ks=[p for p in partial['points'] if p['label'].startswith('kspacing_')]
        if [p['ENCUT_eV'] for p in cuts]!=[650,750,850,950,1050] or len(ks)!=1:raise ValueError('Original adaptive scan differs')
        coarse=gamma_mesh(source_atoms.cell.array,.20);fine=gamma_mesh(source_atoms.cell.array,.16)
        if any(p['kmesh']!=coarse for p in cuts) or ks[0]['kmesh']!=fine or ks[0]['ENCUT_eV']!=1050:raise ValueError('Original mesh refinement differs')
        cutoff=static_difference(actual['cut950'],actual['cut1050'],16);kpoint=static_difference(actual['cut1050'],actual[ks[0]['label']],16)
        if not cutoff['accepted'] or not kpoint['accepted']:raise ValueError('Inherited cut/k gate failed independently')
        seed_bytes=z.read(prefix+'relax1/CONTCAR');seed=Structure.from_str(seed_bytes.decode(),fmt='poscar')
        if len(seed)!=16 or seed.composition.get_el_amt_dict()!={'Li':4.,'C':4.,'O':8.} or [s.specie.symbol for s in seed]!=source_atoms.get_chemical_symbols() or seed.volume<=0:raise ValueError('Interrupted restart seed composition/cell invalid')
        distances=seed.distance_matrix.copy();np.fill_diagonal(distances,np.inf);minimum=float(distances.min())
        motif=screen_oxalate_motif(seed)
        if minimum<.6 or not motif['geometric_motif_passed']:raise ValueError('Restart seed overlap or oxalate motif invalid')
        xml=z.read(prefix+'relax1/vasprun.xml')
        try:ET.fromstring(xml);well_formed=True
        except ET.ParseError:well_formed=False
        memory={}
        for label in ['cut1050','relax1']:
            import re
            text=z.read(prefix+label+'/OUTCAR').decode(errors='replace');m=re.search(r'total amount of memory used by VASP MPI-rank0\s+([\d.]+)',text)
            memory[label]=float(m[1]) if m else None
    return dict(case=entry['case'],source_failed_job=195048,source_archive_receipt=receipt,source_package_manifest_sha256=sha((package/'manifest.json').read_bytes()),actual_six_closed_scans_raw_audited=True,raw_scan_checks=checks,inherited_initial_cutoff_control=cutoff,inherited_initial_kpoint_control=kpoint,selected_ENCUT_eV=1050,selected_kmesh=fine,
        restart_seed_CONTCAR_sha256=sha(seed_bytes),failed_relaxation_XML_sha256=sha(xml),failed_XML_well_formed=well_formed,observed_ionic_calculations_started=xml.count(b'<calculation>'),observed_ionic_calculations_closed=xml.count(b'</calculation>'),
        restart_seed_geometry_only=dict(atoms=16,composition=seed.composition.get_el_amt_dict(),volume_A3=seed.volume,minimum_pair_distance_A=minimum,oxalate_motif=motif,quantum_force_or_stress_admitted=False),initial_VASP_reported_memory_KiB=memory,
        source_failed_geometry_is_not_a_converged_parent=True,memory_growth_root_cause_proven=False,independent_restart_seed_only=True,new_DFT_calculations=0,analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())

if __name__=='__main__':
    out=ROOT/'results/oxalate_failed_scans_and_restart_seed_raw_audit_v1.json'
    if out.exists():raise ValueError('Do not overwrite raw audit')
    result=audit();out.write_text(json.dumps(result,indent=2),encoding='utf-8');out.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(scans_raw_verified=6,initial_controls=[result['inherited_initial_cutoff_control'],result['inherited_initial_kpoint_control']],restart_seed_geometry_passed=True,parent_admitted=False)))
