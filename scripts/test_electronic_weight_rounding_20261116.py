import copy,json,sys,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
from crystal_electronic_ingest import checked_sampled_edges
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=ROOT/'results/crystal_cohort_wave3_convergence_recovery_GPU_v1_raw/job196741/collection_receipt.json';r=json.loads(p.read_bytes());rows=[]
    with zipfile.ZipFile(ROOT/r['local_file']) as z:
        prefix=f"campaigns/crystal_cohort_wave3_convergence_recovery_GPU_v1/{r['case']}/job_196741/"
        for label in ('final_static','final_cutoff_control','final_kpoint_control'):
            root=ET.fromstring(z.read(prefix+label+'/vasprun.xml'));result=checked_sampled_edges(root);rows.append(dict(label=label,kpoints=result['sampled_kpoints'],accepted=True))
            broken=copy.deepcopy(root);node=broken.find("kpoints/varray[@name='weights']/v");node.text=f'{float(node.text)+.001:.8f}'
            try:checked_sampled_edges(broken)
            except ValueError:pass
            else:raise AssertionError('Corrupted normalization admitted')
            broken=copy.deepcopy(root);array=broken.find("kpoints/varray[@name='weights']");array.remove(array[0])
            try:checked_sampled_edges(broken)
            except ValueError:pass
            else:raise AssertionError('Missing k-point weight admitted')
    record=dict(real_outputs=rows,corrupted_sum_rejections=3,missing_weight_rejections=3,passed=True,new_DFT_calls=0)
    (ROOT/'results/electronic_weight_rounding_validation_20261116.json').write_text(json.dumps(record,indent=2),encoding='utf-8');print(json.dumps(record))
if __name__=='__main__':main()
