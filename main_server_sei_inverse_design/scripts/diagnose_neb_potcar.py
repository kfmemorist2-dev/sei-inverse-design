from pathlib import Path
import hashlib
import json
import os

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

if __name__=='__main__':
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    d=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'
    valid=(ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR').read_bytes()
    failed=(d/'neb/image00/POTCAR').read_bytes()
    first=next((i for i,(a,b) in enumerate(zip(valid,failed)) if a!=b),min(len(valid),len(failed)))
    report=dict(valid_bytes=len(valid),failed_bytes=len(failed),first_differing_byte=first,
        valid_sha256=hashlib.sha256(valid).hexdigest(),failed_sha256=hashlib.sha256(failed).hexdigest(),
        failed_has_extra_separator_newline=b'End of Dataset\n\n' in failed,
        remove_extra_separator_newline_matches_valid=failed.replace(b'End of Dataset\n\n',b'End of Dataset\n')==valid,
        failed_dataset_markers=failed.count(b'End of Dataset'),valid_dataset_markers=valid.count(b'End of Dataset'))
    (ROOT/'reports/NEB_POTCAR_failure_diagnosis.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
