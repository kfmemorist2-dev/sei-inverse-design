from pathlib import Path
import json
import os

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

if __name__=='__main__':
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    candidate=json.loads((ROOT/'reports/SevenNet_bulk_finetune_candidate.json').read_text())
    os.environ['SEI_MODEL_CHECKPOINT']=candidate['candidate']
    os.environ['SEI_MODEL_REPORT_SUFFIX']='_ft_bulk_pilot'
    from validate_sevennet_elastic import main
    main()
