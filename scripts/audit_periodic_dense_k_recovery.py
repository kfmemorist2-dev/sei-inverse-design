"""Recompute dense-k convergence from both preserved V100 and recovered P40 XML."""
from pathlib import Path
import hashlib
import io
import json
import tempfile
import zipfile
import numpy as np
from pymatgen.io.vasp import Incar
from queue_dedicated_DFT_parity import charge_and_result
from periodic_DFT_contract import compare_static

ROOT=Path(__file__).resolve().parents[1]

def sha(data):return hashlib.sha256(data).hexdigest()

def load_checkpoint(record,folder):
    path=folder/record['local_file']
    if sha(path.read_bytes())!=record['sha256']:raise ValueError('Checkpoint SHA differs')
    return zipfile.ZipFile(path)

def read_case(z,prefix,name,package):
    report=json.loads(z.read(prefix+'partial_result.json'))
    row=next(r for r in report['results'] if r.get('name',r.get('endpoint'))==name)
    with zipfile.ZipFile(io.BytesIO(z.read(prefix+name+'_raw.zip'))) as raw,tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        for key in ['vasprun.xml','INCAR','KPOINTS','POSCAR']:
            data=raw.read(key);(folder/key).write_bytes(data)
            expected=row['XML_sha256'] if key=='vasprun.xml' else package['files'].get(name+'/'+key)
            if expected and sha(data)!=expected:raise ValueError('Raw fingerprint differs '+key)
        actual=charge_and_result(folder)
        if actual['charge_e']!=0 or actual['NELECT']!=232 or len(actual['forces_eV_A'])!=50:raise ValueError('Quantum state differs')
        incar=Incar.from_file(folder/'INCAR')
        if incar.get('LHFCALC',False) or incar['IBRION']!=-1 or incar['ISPIN']!=1:raise ValueError('Not scalar PBE static')
        if b'OpenACC runtime initialized' not in raw.read('vasp.stdout'):raise ValueError('No actual GPU evidence')
        if abs(actual['energy_eV']-row['energy_eV'])>1e-7:raise ValueError('Energy/report differs')
        for key,value in [('forces_eV_A',actual['forces_eV_A']),('stress_VASP_compressive_GPa',actual['stress_VASP_kbar']*.1)]:
            if not np.allclose(value,row[key],atol=1e-8,rtol=0):raise ValueError('Derivative/report differs')
        actual['stress_VASP_compressive_GPa']=actual['stress_VASP_kbar']*.1
        return actual,raw.read('POSCAR'),dict(XML_sha256=row['XML_sha256'],ENCUT_eV=incar['ENCUT'],KPOINTS=raw.read('KPOINTS').decode())

def main():
    package=json.loads((ROOT/'deployment/periodic_kfine_P40_v1/manifest.json').read_text())
    old=package['source_recovery']['source_checkpoint']
    folder=ROOT/'results/dedicated_checkpoints/20261105T224716Z'
    new=next(r for r in json.loads((folder/'manifest.json').read_text())['checkpoints'] if r['job']=='periodic_kfine_P40_v1_20261105')
    original=json.loads((ROOT/'deployment/periodic_DFT_elastic_LiF050_reg0_v1/manifest.json').read_text())
    with load_checkpoint(old,ROOT/'results/dedicated_checkpoints/20261105T145612Z') as z0,load_checkpoint(new,folder) as z1:
        p0='queue/'+old['job']+'/';p1='queue/'+new['job']+'/'
        provenance=[json.loads(z.read(p+'provenance.json')) for z,p in [(z0,p0),(z1,p1)]]
        if provenance[1]['package']!=package or provenance[0]['package']!=original:raise ValueError('Actual package differs')
        if provenance[0]['PAW_sha256']!=provenance[1]['PAW_sha256']:raise ValueError('PAW differs across hosts')
        ref,g0,m0=read_case(z0,p0,'reference1250',original)
        cut,g1,m1=read_case(z0,p0,'cut1450',original)
        fine,g2,m2=read_case(z1,p1,'kfine1250',package)
        if not g0==g1==g2:raise ValueError('Fixed geometry differs')
        if g0!=(ROOT/'deployment/periodic_DFT_elastic_LiF050_reg0_v1/POSCAR').read_bytes():raise ValueError('Source geometry differs')
    cutoff=compare_static(ref,cut,original['thresholds']);dense=compare_static(ref,fine,original['thresholds'])
    result=dict(cutoff_comparison=cutoff,dense_k_comparison=dense,
        frozen_geometry_convergence_passed=bool(cutoff['accepted'] and dense['accepted']),
        cases=[m0,m1,m2],source_checkpoints=[old,new],PAW_sha256=provenance[0]['PAW_sha256'],
        fixed_geometry_max_force_eV_A=float(np.linalg.norm(fine['forces_eV_A'],axis=1).max()),
        relaxed_geometry_admitted=False,DFT_Cij_admitted=False,production_MD_admitted=False,
        limitation='Frozen single 50-atom geometry only; stress/force must be converged again at the final relaxed geometry. No mixture ranking or DFT elastic tensor.')
    out=ROOT/'results/periodic_dense_k_recovery_raw_audit_v1';out.mkdir(exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(result,indent=2))
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(result))

if __name__=='__main__':main()
