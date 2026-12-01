import json
import os
from pathlib import Path
import sys

rank = int(os.environ['OMPI_COMM_WORLD_LOCAL_RANK'])
devices = os.environ['CUDA_VISIBLE_DEVICES'].split(',')
if len(devices) != 2 or rank not in (0, 1):
    raise RuntimeError('Expected two local ranks and two allocated CUDA devices')
device = devices[rank]
Path(f'rank_gpu_binding_{rank}.json').write_text(json.dumps(dict(rank=rank, device=device, pid=os.getpid())))
os.environ['CUDA_VISIBLE_DEVICES'] = device
os.execv(sys.argv[1], sys.argv[1:])
