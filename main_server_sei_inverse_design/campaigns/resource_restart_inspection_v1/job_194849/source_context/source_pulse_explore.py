"""Explicit finite-field exploratory extension of the reconstructed interface.

This is not author HAIR, constant potential, or admitted production. Original
periodic reference and the held bulk-dependent array are preserved separately.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import time
import numpy as np
from pipeline import ROOT, ELEMENTS, FF, GPU, common, execute, read_data, read_dump, read_json, write_json, write_data, digest, event
from source_interface_reference import MODEL

BASE = ROOT/'06_runs/source_pulse_exploratory_20261030'
OUT = ROOT/'08_results/source_pulse_exploratory_20261030'
INPUTS = ROOT/'03_models/source_pulse_exploratory_20261030'
DT_PS = .00005
CHUNK = 1000000  # 50 ps; every waveform is visited before long extension.
END = 14000000   # 500 ps active program + 200 ps common field-off observation.


def prepare():
    assert os.environ.get('SLURM_JOB_ID')
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT/'frozen.json').exists():
        return
    frozen = read_json(ROOT/'08_results/source_interface_reference_20261029/GPU_frozen_inputs.json')
    assert frozen['completed']
    protocols = read_json(ROOT/'04_protocols/protocols.json')
    assert len(protocols) == 57
    for rep in [1, 2, 3]:
        info = read_json(MODEL/f'rep{rep}/identity.json')
        source = MODEL/f'GPU_starts/rep{rep}/POSCAR'
        expected = next(c for c in frozen['cases'] if c['replica'] == rep)['hashes']['POSCAR']
        assert digest(source) == expected
        lines = source.read_text().splitlines()
        scale = float(lines[1]); cell = np.array([list(map(float, x.split())) for x in lines[2:5]])*scale
        assert np.allclose(cell, np.diag([10.5,10.5,26.5]))
        n = sum(map(int, lines[6].split())); assert n == 204
        k = 8 if lines[7].lower().startswith('s') else 7
        cartesian = lines[k].lower().startswith(('c','k'))
        ordered = np.array([list(map(float, x.split()[:3])) for x in lines[k+1:k+1+n]])
        ordered = ordered*scale if cartesian else ordered@cell
        xyz = np.zeros_like(ordered); xyz[np.array(info['poscar_order_to_original_id'])-1] = ordered
        lengths = np.diag(cell); xyz = np.mod(xyz, lengths)
        raw, _ = read_data(MODEL/f'rep{rep}/initial.data')
        symbols = [ELEMENTS[int(t)-1] for t in raw[:,1]]
        dest = INPUTS/f'rep{rep}'; dest.mkdir(parents=True, exist_ok=True)
        write_data(dest/'initial.data', symbols, xyz, np.zeros(n), lengths)
        shutil.copy2(MODEL/f'rep{rep}/identity.json', dest/'identity.json')
        write_json(dest/'initialization.json', dict(source_POSCAR=str(source),source_sha256=digest(source),
            source='Same frozen post-DFT-relax geometry; no waiting for AIMD',
            charge='New neutral QEq solution', velocity_seed=830100+rep*193,
            boundary='p p f with explicit reflecting walls at z=0 and z=26.5 A',
            scientific_change='Nonperiodic field direction replaces original periodic z. No second metal slab or synthetic products added.'))
    # Prioritize zero/DC/duty/period checks, then cover all 56 nonzero programs.
    priorities = [p['index'] for p in protocols if p['family'] in ['zero','dc'] or
        (p['family']=='unipolar' and p['target_RMS_V_A']==.01 and p['period_ps']==20)]
    order = priorities+[p['index'] for p in protocols if p['index'] not in priorities]
    write_json(OUT/'protocols.json', protocols)
    tasks = [dict(protocol_index=i,replica=rep) for rep in [1,2,3] for i in order]
    write_json(OUT/'tasks.json', tasks)
    write_json(OUT/'frozen.json', dict(exploratory=True, production_admitted=False,
        protocols=57,nonzero_programs=56,replicas=3,tasks=171,atoms=204,timestep_fs=.05,
        active_ps=500,common_field_off_ps=200,chunk_ps=50,
        protocols_sha256=digest(OUT/'protocols.json'),forcefield_sha256=digest(FF),engine_sha256=digest(GPU),
        initial_sha256={str(rep):digest(INPUTS/f'rep{rep}/initial.data') for rep in [1,2,3]},
        interpretation='Field-aware ordinary QEq finite-field exploration. Not constant-potential MD, original periodic HAIR, validated electrolyte chemistry, or evidence of a functional continuous SEI.',
        boundary='p p f; reflective walls at cell edges; quantify wall effects before physical interpretation',
        initialization='Frozen post-DFT-relax coordinates, fresh matched 300 K velocities per replica; no AIMD velocities or HAIR alternation claimed.'))
    event('source_pulse_exploratory','prepared',tasks=171)


def header(rep, expr, state=None):
    initial = INPUTS/f'rep{rep}/initial.data'
    text = common(initial,'p p f')
    if state:
        text = text.replace(f'read_data {initial}',f'read_restart {state}')
    return text+f'''group fixed id 1:18
group mobile subtract all fixed
variable EZ equal "{expr}"
variable PHI atom -v_EZ*z
fix FIELD all efield 0 0 v_EZ potential v_PHI
fix_modify FIELD energy yes
fix FREEZE fixed setforce 0 0 0
velocity fixed set 0 0 0
fix WALL all wall/reflect zlo EDGE zhi EDGE
compute TM mobile temp
thermo_modify temp TM
timestep 0.05
'''


def gate():
    prepare(); rows=[]; fields=[]
    for field in [0.,.01,-.01]:
        pair=[]
        for gpu in [False,True]:
            d = OUT/'engine_gate'/f'{"GPU" if gpu else "CPU"}_{field}'
            execute(d,header(1,str(field))+'''run 0
write_dump all custom static.dump id type q x y z fx fy fz modify sort id format float %.16g
print "SEI3_STAGE_DONE"
''',gpu=gpu)
            _,a=read_dump(d/'static.dump'); assert len(a)==204 and np.isfinite(a).all()
            assert abs(a[:,2].sum()) < 1e-5 and abs(a[:,2]).max() < 4
            pair.append(a)
        dq=float(abs(pair[0][:,2]-pair[1][:,2]).max()); df=float(abs(pair[0][:,6:9]-pair[1][:,6:9]).max())
        assert dq<1e-4 and df<1e-2,(field,dq,df)
        fields.append(pair[1][:,2]); rows.append(dict(field=field,max_dq=dq,max_dF=df))
    response=float(abs(fields[1]-fields[2]).max()); assert response>1e-5
    execute(OUT/'engine_gate/dynamic',header(1,'.01')+'''velocity mobile create 300 830293 dist gaussian
fix THERM mobile nvt temp 300 300 100
fix_modify THERM temp TM
thermo 20
run 200
print "SEI3_STAGE_DONE"
''',gpu=True)
    # Exercise the actual segmented run, monitor, bond output and restart path.
    segment(read_json(OUT/'protocols.json')[0],1,2000)
    write_json(OUT/'engine_gate.json',dict(passed=True,tests=rows,field_charge_response=response,
        scope='GPU/CPU force-charge parity and 10fs GPU dynamics only; no chemistry or SEI validity admission.'))
    event('source_pulse_exploratory','engine_gate_passed')


def segment(p,rep,target):
    case=BASE/p['name']/f'rep{rep}'; case.mkdir(parents=True,exist_ok=True)
    progress=read_json(case/'progress.json') if (case/'progress.json').exists() else dict(step=0)
    if progress['step']>=target or (case/'quarantined.json').exists(): return
    previous=Path(progress['restart']) if progress['step'] else None
    d=case/f'to_{target}'
    if d.exists():
        d.rename(case/f'to_{target}_interrupted_{time.time_ns()}')
    # Original expressions use a 0.1fs step clock. Keep all pulse times identical
    # at the new 0.05fs integrator timestep, including the 500ps shutoff.
    expr=re.sub(r'\bstep\b','(step/2.0)',p['lammps_expression'])
    text=header(rep,expr,previous)
    if not previous:
        text+=f'reset_timestep 0\nvelocity mobile create 300 {830100+rep*193} dist gaussian\n'
    text+=f'''fix THERM mobile nvt temp 300 300 100
fix_modify THERM temp TM
variable TT equal c_TM
fix HOT all halt 200 v_TT > 2000 error hard message yes
variable QQ equal charge(all)
fix MON all ave/time 200 1 200 v_EZ v_TT v_QQ file monitor.dat format %.16g
thermo 2000
dump TR all custom 2000 trajectory.dump id type q x y z xu yu zu vx vy vz
dump_modify TR sort id format float %.12g
fix BO all reaxff/bonds 2000 bonds.reaxff
restart 10000 restart
run {target} upto
write_restart final.restart
write_data final.data
print "SEI3_STAGE_DONE"
'''
    _,elapsed=execute(d,text,gpu=True)
    write_json(case/'progress.json',dict(step=target,time_ps=target*DT_PS,restart=str(d/'final.restart'),
        protocol=p['name'],replica=rep,latest_wall_seconds=elapsed,exploratory=True,production_admitted=False))
    event('source_pulse_exploratory','chunk_completed',protocol=p['name'],replica=rep,time_ps=target*DT_PS)


def worker():
    assert read_json(OUT/'engine_gate.json')['passed']
    frozen=read_json(OUT/'frozen.json')
    assert digest(FF)==frozen['forcefield_sha256'] and digest(GPU)==frozen['engine_sha256']
    assert digest(OUT/'protocols.json')==frozen['protocols_sha256']
    assert all(digest(INPUTS/f'rep{r}/initial.data')==frozen['initial_sha256'][str(r)] for r in [1,2,3])
    tasks=read_json(OUT/'tasks.json'); protocols=read_json(OUT/'protocols.json')
    locks=OUT/'claims'; locks.mkdir(exist_ok=True)
    consecutive_failures=0
    # New workers visit a 5ps checkpoint first, then extend the original
    # 50/100/.../700ps schedule. Pulse periods and physical times are unchanged.
    # Already running 50ps segments finish naturally; no trajectory is killed.
    targets=[100000]+list(range(CHUNK,END+1,CHUNK))
    for target in targets:
        for t in tasks:
            p=protocols[t['protocol_index']]; rep=t['replica']
            case=BASE/p['name']/f'rep{rep}'
            if (case/'quarantined.json').exists(): continue
            # One lock per case prevents a faster worker extending it while
            # another is still writing an earlier segment.
            lock=locks/f'p{p["index"]}_rep{rep}'
            try: lock.mkdir()
            except FileExistsError: continue
            write_json(lock/'owner.json',dict(job=os.environ['SLURM_JOB_ID'],time=time.time()))
            try:
                segment(p,rep,target)
                consecutive_failures=0
            except Exception as exc:
                case.mkdir(parents=True,exist_ok=True)
                write_json(case/'quarantined.json',dict(reason=str(exc),target=target,job=os.environ['SLURM_JOB_ID'],
                    scope='Failed trajectory retained, not counted as valid pulse evidence.'))
                event('source_pulse_exploratory','case_quarantined',protocol=p['name'],replica=rep,reason=str(exc))
                consecutive_failures+=1
            finally:
                (lock/'owner.json').unlink(); lock.rmdir()
            if consecutive_failures>=3:
                raise RuntimeError('Three consecutive case failures; stop this worker and preserve diagnostics rather than generate invalid matrix outputs.')
    event('source_pulse_exploratory','worker_finished')


if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID') and os.environ.get('CUDA_VISIBLE_DEVICES')
    ap=argparse.ArgumentParser(); ap.add_argument('stage',choices=['gate','worker']); args=ap.parse_args()
    gate() if args.stage=='gate' else worker()
