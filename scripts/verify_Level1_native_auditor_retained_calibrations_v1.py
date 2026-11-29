"""Exercise the new auditor on retained real host calibration outputs, with no DFT."""
from pathlib import Path
import argparse, json, zipfile
from audit_Level1_parent_native_case_v1 import calibration_audit, member_path, ROOT, sha

class RetainedEvidence:
    """Read original bytes from the retained calibration layout without creating quantum data."""
    def __init__(self, folder):
        self.folder=folder
        self.cert=json.loads((folder/'native_elastic_workflow_approved_v1.json').read_bytes())
        self.report=json.loads((folder/'result.json').read_bytes())
        self.report_member=member_path(self.cert['calibration_report_file'])
        self.native_prefix=member_path(self.report['results'][0]['native_quantum_output_dir'])+'/'
        self.raw=zipfile.ZipFile(folder/'Li2S_raw.zip')
    def read(self, name):
        if name=='snapshot/native_certificate_snapshot.json': return (self.folder/'native_elastic_workflow_approved_v1.json').read_bytes()
        if name==self.report_member: return (self.folder/'result.json').read_bytes()
        if name==str(Path(self.report_member).parent/'GPU_use.json').replace('\\','/'): return (self.folder/'GPU_use.json').read_bytes()
        if name.startswith(self.native_prefix): return self.raw.read(name[len(self.native_prefix):])
        if name.startswith('deployment/native_GPU_elastic_qualification_v1/'): return (ROOT/name).read_bytes()
        raise KeyError(name)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=ROOT/'results/Level1_native_auditor_retained_calibration_regression_v1.json');args=parser.parse_args()
    rows=[]
    for host in ['gpu02','gpu03','gpu04']:
        folder=ROOT/('results/native_GPU_elastic_main_'+host+'_v1')
        evidence=RetainedEvidence(folder)
        try:
            actual=calibration_audit(evidence,'snapshot/',dict(hostname=host),evidence.cert['binary_sha256'])
            previous=json.loads((folder/'analysis.json').read_bytes())
            assert actual['comparison']['accepted'] and previous['accepted']
            for key,value in actual['comparison'].items(): assert value==previous[key]
            rejected=[]
            for label,state,binary in [('wrong_host',dict(hostname='other_host'),evidence.cert['binary_sha256']),
                                       ('wrong_binary',dict(hostname=host),'0'*64)]:
                try: calibration_audit(evidence,'snapshot/',state,binary)
                except ValueError: rejected.append(label)
                else: raise AssertionError('Invalid identity passed: '+label)
            rows.append(dict(hostname=host,source_job=evidence.cert['source_job'],actual_calibration_raw_reaudited=True,
                comparison_byte_values_equal_existing_audit=True,rejected=rejected,comparison=actual['comparison']))
        finally: evidence.raw.close()
    report=dict(retained_real_calibrations=rows,new_native_case_outputs_verified=0,new_DFT_calculations=0,
        actual_calibration_raw_compatibility_passed=True,full_new_LiCl_case_audit_executed=False,
        auditor_sha256=sha((ROOT/'scripts/audit_Level1_parent_native_case_v1.py').read_bytes()))
    out=args.output
    if out.exists(): raise ValueError('Do not overwrite validation')
    out.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report))

if __name__=='__main__': main()
