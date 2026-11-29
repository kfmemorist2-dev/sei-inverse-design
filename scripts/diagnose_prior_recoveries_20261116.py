import hashlib,json,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def main():
    rows=[]
    for job in (196739,196740,196741):
        folder=ROOT/f'results/crystal_cohort_wave3_convergence_recovery_GPU_v1_raw/job{job}'
        receipt=json.loads((folder/'collection_receipt.json').read_bytes());archive=ROOT/receipt['local_file']
        assert hashlib.sha256(archive.read_bytes()).hexdigest()==receipt['sha256']
        prefix=f"campaigns/crystal_cohort_wave3_convergence_recovery_GPU_v1/{receipt['case']}/job_{job}/"
        with zipfile.ZipFile(archive) as z:
            state=json.loads(z.read(prefix+'status.json'));partial=json.loads(z.read(prefix+'partial_result.json'))
            entry=dict(job=job,case=receipt['case'],stage=state['stage'],last_points=[dict(label=p['label'],force=p['max_force_eV_A'],stress=float(abs(np.array(p['stress_GPa'])).max())) for p in partial['points'][-4:]],archive_sha256=receipt['sha256'])
            for row,point in zip(entry['last_points'],partial['points'][-4:]):
                row['ionic_steps']=point['ionic_steps']
                row['CONTCAR_sha256']=hashlib.sha256(z.read(prefix+point['label']+'/CONTCAR')).hexdigest()
                row['force_stop_message']='reached required accuracy - stopping structural energy minimisation' in z.read(prefix+point['label']+'/vasp.stdout').decode(errors='replace')
            if job==196741:
                points=[]
                for label in ('final_static','final_cutoff_control','final_kpoint_control'):
                    xml=ET.fromstring(z.read(prefix+label+'/vasprun.xml'));w=[v.text.strip() for v in xml.findall("kpoints/varray[@name='weights']/v")]
                    bands=xml.findall('calculation')[-1].findall('eigenvalues/array/set/set/set')
                    points.append(dict(label=label,weight_count=len(w),eigenvalue_kpoint_count=len(bands),weight_sum=sum(map(float,w)),first_weights=w[:3]))
                entry['electronic_weight_diagnostic']=points
        rows.append(entry)
    (ROOT/'results/prior_recovery_cause_diagnostics_20261116.json').write_text(json.dumps(rows,indent=2),encoding='utf-8');print(json.dumps(rows))
if __name__=='__main__':main()
