"""Slurm-only simulation and source checks for the third SEI system.

Each admission check is explicit. No CPU fallback is allowed for a GPU stage.
The common output preserves actual coordinates, charges, and atom ancestry.
"""
from pathlib import Path
import argparse,hashlib,json,os,re,subprocess,time,sys,shutil,concurrent.futures,socket
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FF=ROOT/'02_forcefield/ffield_liu2021_publisher_SI.reax'
CPU=Path('/public/software/lammps-22Jul2025/bin/lmp')
GPU=ROOT/'runtime/gpu2025_cuda124/lmp'
ELEMENTS=['C','H','O','S','Li','F','N']
MASS=[12.011,1.008,15.999,32.06,6.94,18.998403,14.007]


def read_json(path):return json.loads(path.read_text())
def write_json(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(obj,indent=2)+'\n')
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def event(stage,status,**kw):
    with (ROOT/'09_progress/progress.jsonl').open('a') as f:
        f.write(json.dumps(dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),stage=stage,status=status,
            slurm_job=os.environ.get('SLURM_JOB_ID'),**kw))+'\n')


def write_data(path,symbols,positions,charges,lengths):
    lines=['Literature-constrained third-system reconstruction','',f'{len(symbols)} atoms','7 atom types','']
    lines += [f'0 {lengths[k]:.12g} {a}lo {a}hi' for k,a in enumerate('xyz')]
    lines+=['','Masses','']+[f'{i} {m}' for i,m in enumerate(MASS,1)]+['','Atoms # charge','']
    lines += [f'{i} {ELEMENTS.index(s)+1} {q:.12g} '+' '.join(f'{x:.12g}' for x in p)
              for i,(s,p,q) in enumerate(zip(symbols,positions,charges),1)]
    path.write_text('\n'.join(lines)+'\n')


def read_data(path):
    text=path.read_text();lengths=np.array([float(re.search(rf'^\S+ (\S+) {a}lo {a}hi$',text,re.M)[1]) for a in 'xyz'])
    block=text.split('Atoms # charge\n',1)[1].split('\nVelocities',1)[0]
    a=np.array([list(map(float,x.split())) for x in block.splitlines() if x.strip()]);a=a[np.argsort(a[:,0])]
    assert np.isfinite(a).all()
    return a,lengths


def read_dump(path):
    lines=path.read_text().splitlines();start=next(i for i,x in enumerate(lines) if x.startswith('ITEM: ATOMS'))
    cols=lines[start].split()[2:];a=np.array([list(map(float,x.split())) for x in lines[start+1:] if x.strip()])
    return cols,a[np.argsort(a[:,0])]


def common(data,boundary='p p p'):
    return f'''units real
atom_style charge
atom_modify map array
boundary {boundary}
read_data {data}
pair_style reaxff {ROOT/'02_forcefield/reax_output.control'} safezone 4.0 mincap 200
pair_coeff * * {FF} C H O S Li F N
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
fix Q all qeq/reaxff 1 0.0 10.0 1.0e-8 reaxff maxiter 500
timestep 0.1
thermo 1000
thermo_style custom step atoms temp pe ke etotal press density
thermo_modify flush yes lost error
'''


def execute(directory,text,gpu=False):
    dedicated = (os.environ.get('SEI3_DEDICATED_COMPUTE') == '1'
                 and socket.gethostname().upper() == 'v100_cluster'
                 and str(ROOT).startswith('<V100_SERVER_ROOT>/sei_field_programming/'))
    assert os.environ.get('SLURM_JOB_ID') or dedicated, 'Compute requires Slurm or the authorized dedicated host'
    directory.mkdir(parents=True,exist_ok=True)
    for name in ['in.lammps','stdout.log','log.lammps','execution.json']:
        old=directory/name
        if old.exists():
            attempt=os.environ.get('SLURM_JOB_ID') or time.strftime('dedicated_%Y%m%dT%H%M%SZ',time.gmtime())
            archived=directory/'previous_attempts'/f"before_{attempt}"
            archived.mkdir(parents=True,exist_ok=True);shutil.copy2(old,archived/name)
    inp=directory/'in.lammps';inp.write_text(text)
    command=[str(GPU),'-k','on','g','1','-sf','kk','-pk','kokkos','neigh','half','newton','on'] if gpu else [str(CPU)]
    if gpu:
        assert os.environ.get('CUDA_VISIBLE_DEVICES'),'No allocated CUDA device; refusing CPU fallback'
        with (directory/'gpu_hardware.txt').open('w') as hw:
            subprocess.run(['nvidia-smi','--query-gpu=index,name,uuid,driver_version,memory.total',
                '--format=csv,noheader'],stdout=hw,stderr=subprocess.STDOUT,check=True)
    command+=['-in',str(inp),'-log','log.lammps']
    start=time.monotonic()
    with (directory/'stdout.log').open('w') as f:
        result=subprocess.run(command,cwd=directory,stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,OMP_NUM_THREADS='1'))
    elapsed=time.monotonic()-start
    raw=(directory/'stdout.log').read_text(errors='replace')
    write_json(directory/'execution.json',dict(command=command,returncode=result.returncode,wall_seconds=elapsed,
        input_sha256=digest(inp),ffield_sha256=digest(FF),cuda_visible_devices=os.environ.get('CUDA_VISIBLE_DEVICES')))
    if result.returncode or 'SEI3_STAGE_DONE' not in raw:raise RuntimeError(f'Engine stage failed: {directory}')
    if gpu and 'reaxff/kk' not in raw:raise RuntimeError('GPU pair backend not proven')
    return raw,elapsed


def xyz(path):
    lines=path.read_text().splitlines();n=int(lines[0]);data=[l.split() for l in lines[2:] if l.strip()]
    assert len(data)==n
    return [a[0] for a in data],np.array([list(map(float,a[1:4])) for a in data])


def prepare():
    spec=read_json(ROOT/'03_models/provenance.json');mols=read_json(ROOT/'03_models/molecules.json')
    assert digest(FF)==read_json(ROOT/'02_forcefield/provenance.json')['forcefield_sha256']
    tests={};testroot=ROOT/'08_results/source_checks'/os.environ['SLURM_JOB_ID']
    for name in ['DOL','FSIH_test','Li_isolated']+[f'Li_bcc_a{a}' for a in [3.15,3.325,3.5,3.675,3.85]]:
        data=ROOT/'03_models/tests'/f'{name}.data';d=testroot/name
        relax='min_style fire\nminimize 0.0 1.0e-5 10000 100000\n' if name in ['DOL','FSIH_test'] else 'run 0\n'
        raw,_=execute(d,common(data)+relax+'''write_dump all custom final.dump id type q x y z fx fy fz modify sort id format float %.16g
variable EP equal pe
print "SOURCE_PE $(v_EP:%.16g)"
print "SEI3_STAGE_DONE"
''')
        energy=float(re.search(r'^SOURCE_PE (\S+)',raw,re.M)[1]);cols,a=read_dump(d/'final.dump')
        assert np.isfinite(a).all() and abs(a[:,2].sum())<1e-5
        tests[name]=dict(energy_kcal_mol=energy,max_abs_charge_e=float(abs(a[:,2]).max()),atoms=len(a),
            warnings=[l for l in raw.splitlines() if l.startswith('WARNING')])
        if name=='FSIH_test':
            m=next(m for m in mols if m['name']==name);distances={}
            for bond in m['bonds']:
                i,j=bond['i'],bond['j'];pair='-'.join(sorted([m['symbols'][i],m['symbols'][j]]))
                distances.setdefault(pair,[]).append(float(np.linalg.norm(a[i,3:6]-a[j,3:6])))
            tests[name]['bond_lengths_A']=distances
            # Table S1 reports one N-S bond only, two distinct S-F distances,
            # and the S-N-S angle. It does NOT report both N-S bonds as 1.676 A.
            # Atom labels are not provided as coordinates; match the reported
            # short N-S distance, preserve the second as an explicit unknown.
            ns=sorted(distances['N-S']);sf=sorted(distances['F-S'])
            n=m['symbols'].index('N');si=[i for i,x in enumerate(m['symbols']) if x=='S']
            u=a[si[0],3:6]-a[n,3:6];v=a[si[1],3:6]-a[n,3:6]
            angle=float(np.degrees(np.arccos(np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v))))
            tests[name]['S_N_S_angle_deg']=angle
            tests[name]['reference_mapping_note']='SI S5 reports one N-S=1.676, S-F=1.631/1.679, S-O=1.513/1.515, angle=127.7. Unreported second N-S is not assumed equal.'
            tests[name]['unreported_second_NS_A']=ns[1]
            assert abs(ns[0]-1.676)<.05,('Published short N-S deviation',ns)
            assert max(abs(np.array(sf)-[1.631,1.679]))<.05,('Published S-F deviation',sf)
            assert max(abs(np.array(distances['O-S'])-1.514))<.05
            assert abs(angle-127.7)<5.,('Published S-N-S angle deviation',angle)
    lattice=np.array([3.15,3.325,3.5,3.675,3.85]);peratom=np.array([tests[f'Li_bcc_a{a}']['energy_kcal_mol']/128 for a in lattice])
    k=int(peratom.argmin());cohesion=(peratom[k]-tests['Li_isolated']['energy_kcal_mol'])/23.060549
    assert 0<k<len(lattice)-1 and cohesion<0,('Li source cohesive sanity failed',lattice,peratom,cohesion)
    packed=[]
    for rep in [1,2,3]:
        d=ROOT/'03_models/packed_bulk'/f'rep{rep}'
        with (d/'packmol.inp').open() as f,(d/'packmol.log').open('w') as log:
            r=subprocess.run(['<MAIN_SERVER_ROOT>/lmb_md/packmol-master/packmol'],stdin=f,stdout=log,stderr=subprocess.STDOUT,cwd=d)
        assert r.returncode==0 and 'Success!' in (d/'packmol.log').read_text()
        symbols,pos=xyz(d/'packed.xyz');expected=[];charges=[];parents=[];cursor=1
        for name,n in [('DOL',64),('FSI',32)]:
            m=next(m for m in mols if m['name']==name)
            for index in range(n):
                expected+=m['symbols'];charges+=m['formal_charges']
                parents.append(dict(kind=name,index=index+1,atom_ids=list(range(cursor,cursor+len(m['symbols']))),bonds=m['bonds']))
                cursor+=len(m['symbols'])
        expected+=['Li']*32;charges+=[1]*32
        assert symbols==expected and len(symbols)==1024 and sum(charges)==0
        lengths=[21,21,spec['choices']['initial_bulk_z_A']]
        write_data(d/'initial.data',symbols,pos,charges,lengths)
        write_json(d/'identity.json',dict(parents=parents,ionic_Li_atom_ids=list(range(cursor,cursor+32)),
            seed=spec['choices']['packmol_seeds'][rep-1]))
        packed.append(dict(replica=rep,atoms=len(symbols),initial_sha256=digest(d/'initial.data')))
    proof=dict(passed=True,scope='Published parameter extraction, engine load, isolated neutral reference geometry and Li cohesion sanity; not a full HAIR reproduction.',
        forcefield_sha256=digest(FF),tests=tests,Li_lowest_grid_a_A=float(lattice[k]),Li_cohesion_eV_atom=float(cohesion),packed=packed)
    write_json(testroot/'report.json',proof);write_json(ROOT/'08_results/source_gate/report.json',proof);event('source_gate','passed',output=str(testroot/'report.json'))


def bulk(rep):
    assert read_json(ROOT/'08_results/source_gate/report.json')['passed']
    assert read_json(ROOT/'08_results/engine_gate/report.json')['passed']
    assert read_json(ROOT/'08_results/preparation_gate/report.json')['passed']
    assert read_json(ROOT/'08_results/prepared_bulk_nvt_v2/report.json')['passed']
    d=ROOT/'06_runs/bulk_equilibration'/f'rep{rep}'
    data=ROOT/'06_runs/bulk_preparation_nvt_v2'/f'rep{rep}'/'prepared.data'
    # All temporary constraints were removed in the CPU preparation stage.
    text=common(data)+f'''
reset_timestep 0
fix THERM all npt temp 300 300 10 z 1.0 1.0 100
variable RHO equal density
variable TEMP equal temp
fix STOPLOW all halt 1000 v_RHO < 0.8 error hard message yes
fix STOPHIGH all halt 1000 v_RHO > 2.5 error hard message yes
fix MON all ave/time 100 1 100 v_TEMP v_RHO file monitor.dat format "%24.16g"
dump TR all custom 1000 trajectory.dump id type q x y z xu yu zu
dump_modify TR sort id format float %.12g
fix BO all reaxff/bonds 1000 bonds.reaxff
restart 50000 restart.periodic
run 1000000
write_data bulk.final.data
write_restart bulk.final.restart
print "SEI3_STAGE_DONE"
'''
    execute(d,text,gpu=True);write_json(d/'completed.json',dict(passed=True,replica=rep,steps=1000000,elapsed_ps=100,ffield_sha256=digest(FF)))
    event('bulk_equilibration','completed',replica=rep)


def assemble(rep):
    src=ROOT/'06_runs/bulk_equilibration'/f'rep{rep}';assert read_json(src/'completed.json')['passed']
    assert read_json(ROOT/'08_results/bulk_gate/report.json')['passed']
    a,lengths=read_data(src/'bulk.final.data');assert len(a)==1024 and min(lengths)>10
    identity=read_json(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'identity.json')
    positions=a[:,3:6].copy()
    if a.shape[1]>=9:positions+=a[:,6:9]*lengths
    for group in identity['parents']:
        indices=np.array(group['atom_ids'])-1;center=positions[indices].mean(axis=0)
        positions[indices]-=np.floor(center/lengths)*lengths
    for atom in identity['ionic_Li_atom_ids']:positions[atom-1]%=lengths
    # Preserve every molecule while adding explicit metallic plates and no z image.
    bottom=[];top=[];lattice=3.5
    for layer in range(6):
        shift=.5*(layer%2)
        for i in range(6):
            for j in range(6):bottom.append([(i+shift)*lattice,(j+shift)*lattice,5+layer*lattice/2])
    bottom=np.array(bottom);lower_top=float(bottom[:,2].max());buffer=4.
    liquid_shift=lower_top+buffer
    upper_low=liquid_shift+lengths[2]+buffer
    top=bottom.copy();top[:,2]+=upper_low-5
    zhi=float(top[:,2].max()+5)
    allpos=np.vstack([bottom,top,positions+[0,0,liquid_shift]])
    symbols=['Li']*432+[ELEMENTS[int(t)-1] for t in a[:,1]]
    charges=np.r_[np.zeros(432),a[:,2]]
    dest=ROOT/'03_models/interface'/f'rep{rep}';dest.mkdir(parents=True,exist_ok=True)
    # Avoid hiding overlaps caused by molecule unwrapping at the periodic-liquid edge.
    delta=allpos[432:,None,:]-allpos[None,:432,:]
    delta[:,:,:2]-=np.rint(delta[:,:,:2]/21.)*21.
    nearest=np.linalg.norm(delta,axis=2).min(axis=1)
    geometry=dict(minimum_liquid_metal_separation_A=float(nearest.min()),
        nearest_separation_by_element={s:float(nearest[np.array(symbols[432:])==s].min()) for s in sorted(set(symbols[432:]))},
        atoms_outside_nonperiodic_box=int(((allpos[:,2]<=0)|(allpos[:,2]>=zhi)).sum()),
        scope='Catastrophic-overlap screen only; does not establish a relaxed or equilibrated interface.')
    write_json(dest/'initial_geometry_qc.json',geometry)
    assert geometry['minimum_liquid_metal_separation_A']>1.0 and not geometry['atoms_outside_nonperiodic_box'],geometry
    write_data(dest/'initial.data',symbols,allpos,charges,[21,21,zhi])
    info=dict(replica=rep,atoms=1456,metal_lower_atom_ids=list(range(1,217)),metal_upper_atom_ids=list(range(217,433)),
        fixed_atom_ids=list(range(1,73))+list(range(361,433)),
        parents=[dict(group,atom_ids=[i+432 for i in group['atom_ids']]) for group in identity['parents']],
        ionic_Li_atom_ids=[i+432 for i in identity['ionic_Li_atom_ids']],
        lower_surface_initial_A=lower_top,upper_surface_initial_A=upper_low,
        box_A=[21,21,zhi],bulk_NPT_density_g_cm3=float(sum(MASS[int(t)-1] for t in a[:,1])*1.6605390666/np.prod(lengths)),
        bulk_concentration_M=float(32/(np.prod(lengths)*.000602214076)),
        initial_geometric_gap_concentration_M=float(32/(21*21*(upper_low-lower_top)*.000602214076)),
        preparation='Separate bulk NPT then intact-molecule unwrapping and metal contact. No joint pre-SEI equilibration.',
        initial_geometry_qc=geometry,
        bulk_final_data_sha256=digest(src/'bulk.final.data'),initial_data_sha256=digest(dest/'initial.data'))
    write_json(dest/'identity.json',info)
    return info


def interface_header(rep,expression):
    d=ROOT/'03_models/interface'/f'rep{rep}';info=read_json(d/'identity.json')
    return common(d/'initial.data','p p f')+f'''group lower id 1:216
group upper id 217:432
group fixed id 1:72 361:432
group mobile subtract all fixed
group electrolyte_origin id 433:1456
group mobile_metal_origin subtract mobile electrolyte_origin
variable EZ equal "{expression}"
variable PHI atom -v_EZ*z
fix FIELD all efield 0.0 0.0 v_EZ potential v_PHI
fix_modify FIELD energy yes
fix FREEZE fixed setforce 0.0 0.0 0.0
velocity fixed set 0.0 0.0 0.0
fix WALL all wall/reflect zlo EDGE zhi EDGE
compute TM mobile temp
compute TE electrolyte_origin temp/com
compute TL mobile_metal_origin temp/com
thermo_modify temp TM
'''


def gpu_gate():
    assert read_json(ROOT/'08_results/source_gate/report.json')['passed']
    # Validate actual static q/E coupling and CPU/device parity on the same structure.
    info=assemble(1);tests=[];chargearrays=[]
    for field in [0.,.01,-.01]:
        arrays=[]
        for gpu in [False,True]:
            d=ROOT/'08_results/gpu_gate'/f"{'GPU' if gpu else 'CPU'}_E{field}"
            raw,_=execute(d,interface_header(1,str(field))+'''run 0
write_dump all custom static.dump id type q x y z fx fy fz modify sort id format float %.16g
print "SEI3_STAGE_DONE"
''',gpu=gpu)
            _,a=read_dump(d/'static.dump');assert len(a)==1456 and np.isfinite(a).all()
            assert abs(a[:,2].sum())<1e-5 and abs(a[:,2]).max()<4
            arrays.append(a)
        dq=float(abs(arrays[0][:,2]-arrays[1][:,2]).max());df=float(abs(arrays[0][:,6:9]-arrays[1][:,6:9]).max())
        assert dq<1e-4 and df<1e-2,('CPU/GPU static parity',field,dq,df)
        chargearrays.append(arrays[1][:,2]);tests.append(dict(field_V_A=field,max_dq=dq,max_dF_kcal_mol_A=df,
            lower_electrode_charge_e=float(arrays[1][:216,2].sum()),upper_electrode_charge_e=float(arrays[1][216:432,2].sum())))
    polarization=float(abs(chargearrays[1]-chargearrays[2]).max())
    assert polarization>1e-5,'E field did not produce a resolved self-consistent charge response'
    # Exercise the same field/frozen groups/NVT/monitor/reaction-output path
    # as a production run, on an explicitly diagnostic copy.
    text=interface_header(1,'0.01')+'''reset_timestep 0
velocity mobile create 300 674185 dist gaussian
fix NVT mobile nvt temp 300 300 10
fix_modify NVT temp TM
variable T equal c_TM
variable QTOTAL equal charge(all)
variable TE equal c_TE
variable TL equal c_TL
variable VE equal vcm(electrolyte_origin,z)
variable VL equal vcm(mobile_metal_origin,z)
fix MON all ave/time 10 1 10 v_T v_EZ v_QTOTAL v_TE v_TL v_VE v_VL file monitor.dat format "%24.16g"
dump TR all custom 10 trajectory.dump id type q x y z xu yu zu vx vy vz
dump_modify TR sort id
fix BO all reaxff/bonds 10 bonds.reaxff
run 100
print "SEI3_STAGE_DONE"
'''
    execute(ROOT/'08_results/gpu_gate/dynamic_smoke',text,gpu=True)
    write_json(ROOT/'08_results/gpu_gate/report.json',dict(passed=True,tests=tests,
        field_polarization_max_dq=polarization,engine_sha256=digest(GPU),field_boundary='nonperiodic z',
        interpretation='Field-aware QEq finite-field model; not a calibrated constant-electrode-potential model.'))
    event('gpu_gate','passed')


def engine_gate():
    """Test the new GPU build before any long GPU dynamics."""
    assert read_json(ROOT/'08_results/source_gate/report.json')['passed']
    assert read_json(ROOT/'08_results/preparation_gate/report.json')['passed']
    manifest=read_json(ROOT/'09_progress/frozen_input_code_manifest.json')['sha256']
    for rel,expected in manifest.items():
        assert digest(ROOT/rel)==expected,('Frozen input/code changed',rel)
    tests=[];charges=[]
    for field in [0.,.01,-.01]:
        arrays=[]
        for gpu in [False,True]:
            d=ROOT/'08_results/engine_gate'/f"{'GPU' if gpu else 'CPU'}_E{field}"
            text=common(ROOT/'03_models/packed_bulk/rep1/initial.data','p p f')+f'''
variable EZ equal {field}
variable PHI atom -v_EZ*z
fix FIELD all efield 0 0 v_EZ potential v_PHI
fix_modify FIELD energy yes
run 0
write_dump all custom static.dump id type q x y z fx fy fz modify sort id format float %.16g
print "SEI3_STAGE_DONE"
'''
            raw,_=execute(d,text,gpu=gpu)
            _,a=read_dump(d/'static.dump');assert len(a)==1024 and np.isfinite(a).all()
            assert abs(a[:,2].sum())<1.e-5 and abs(a[:,2]).max()<4
            arrays.append(a)
        dq=float(abs(arrays[0][:,2]-arrays[1][:,2]).max())
        df=float(abs(arrays[0][:,6:9]-arrays[1][:,6:9]).max())
        assert dq<1.e-4 and df<1.e-2,('CPU/device parity',field,dq,df)
        tests.append(dict(field=field,max_dq=dq,max_dF=df));charges.append(arrays[1][:,2])
    response=float(abs(charges[1]-charges[2]).max());assert response>1.e-5
    write_json(ROOT/'08_results/engine_gate/report.json',dict(passed=True,tests=tests,
        max_q_response=response,engine_sha256=digest(GPU),cpu_executable=str(CPU),
        scope='Static CPU/GPU force-charge parity and field-aware QEq, not electrochemical validation.'))
    event('engine_gate','passed')


def preparation_restraints(rep):
    """Temporary initial packing aid; never present during reaction measurements."""
    info=read_json(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'identity.json')
    a,lengths=read_data(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'initial.data')
    terms=[]
    for p in info['parents']:
        if p['kind']!='FSI':continue
        ids=p['atom_ids']
        for b in p['bonds']:
            i,j=ids[b['i']],ids[b['j']]
            if {int(a[i-1,1]),int(a[j-1,1])}!={4,6}:continue
            delta=a[i-1,3:6]-a[j-1,3:6];delta-=np.rint(delta/lengths)*lengths
            r0=float(np.linalg.norm(delta))
            terms.append(f'bond {i} {j} 500 500 {r0:.12g} {r0:.12g}')
    assert len(terms)==64
    return 'fix PREP all restrain '+' '.join(terms)+'\nfix_modify PREP energy yes\n'


def initial_integrity(directory,rep):
    from analyze import bond_frames,frames
    identity=read_json(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'identity.json')
    st,pairs=list(bond_frames(directory/'bonds.reaxff'))[-1]
    step,cols,a,bounds=list(frames(directory/'trajectory.dump'))[-1]
    assert st==step and len(a)==1024 and np.isfinite(a).all()
    result={}
    for kind in ['DOL','FSI']:
        groups=[p for p in identity['parents'] if p['kind']==kind];intact=0
        for p in groups:
            ids=p['atom_ids']
            heavy=[b for b in p['bonds'] if a[ids[b['i']]-1,1]!=2 and a[ids[b['j']]-1,1]!=2]
            intact+=all(pairs.get(tuple(sorted((ids[b['i']],ids[b['j']]))),0)>=.3 for b in heavy)
        result[kind]=dict(intact=intact,total=len(groups),fraction=intact/len(groups))
    return result


def preparation_check():
    original=initial_integrity(ROOT/'08_results/input_preflight/bulk_short',1)
    d=ROOT/'08_results/preparation_gate/restrained_packing_trial'
    text=common(ROOT/'03_models/packed_bulk/rep1/initial.data')+preparation_restraints(1)+'''min_style fire
minimize 1e-6 1e-6 1000 10000
reset_timestep 0
velocity all create 300 12537 dist gaussian
fix THERM all npt temp 300 300 10 z 1 1 100
dump TR all custom 10 trajectory.dump id type q x y z xu yu zu
dump_modify TR sort id format float %.12g
fix BO all reaxff/bonds 10 bonds.reaxff
run 100
unfix PREP
run 100
write_data diagnostic.final.data
print "SEI3_STAGE_DONE"
'''
    execute(d,text)
    free=initial_integrity(d,1);passed=all(v['fraction']>=.95 for v in free.values())
    proof=dict(passed=passed,unrestrained_random_packing_initialization=original,
        temporary_restraint_then_released=free,
        restraint='Initial S-F distances from RDKit, K=500 kcal mol-1 A-2, applied only during packing minimization and 100-step short warmup; all removed for following 100-step diagnostic.',
        diagnostic_unrestrained_ps=.01,
        scope='Preparation screen only. Full 100 ps unrestrained bulk must still pass chemistry, density, charge and RDF gate.',
        production_preparation='If this check passes: 1 ps restrained bulk warmup, complete restraint removal, then 100 ps unrestrained bulk; none in electrode/pulse runs.',
        warning='Initial unrestrained random packing lost salt S-F bonds without metal or applied field. Those losses are not pulse/SEI evidence.')
    write_json(ROOT/'08_results/preparation_gate/report.json',proof)
    event('preparation_gate','passed' if passed else 'failed',report=proof)
    assert passed,'Unphysical bulk salt loss remains after packing repair. No full reactive/pulse scan admitted.'


def prepare_one_bulk(rep):
    d=ROOT/'06_runs/bulk_preparation_nvt_v2'/f'rep{rep}'
    if (d/'completed.json').exists():
        return read_json(d/'completed.json')
    text=common(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'initial.data')+preparation_restraints(rep)+f'''min_style fire
minimize 1e-6 1e-6 1000 10000
reset_timestep 0
velocity all create 300 {529000+rep*127} dist gaussian
fix THERM all nvt temp 300 300 10
thermo_style custom step atoms temp pe ke etotal press pxx pyy pzz density vol
dump TR all custom 100 trajectory.dump id type q x y z xu yu zu
dump_modify TR sort id format float %.12g
fix BO all reaxff/bonds 100 bonds.reaxff
run 5000
unfix PREP
run 5000
write_data prepared.data
print "SEI3_STAGE_DONE"
'''
    execute(d,text,gpu=False)
    retention=initial_integrity(d,rep)
    passed=all(v['fraction']>=.95 for v in retention.values())
    proof=dict(passed=passed,replica=rep,integrity_after_constraint_release=retention,
        preparation_ensemble='NVT at initial assumed density; no pressure barostat with fix restrain',
        temporary_restrained_ps=.5,unrestrained_after_release_ps=.5,
        full_unrestrained_bulk_equilibration_ps_still_required=100,
        prepared_data_sha256=digest(d/'prepared.data'))
    write_json(d/'completed.json',proof)
    assert passed,('Salt not stable after full preparation release',rep,retention)
    event('bulk_preparation','completed',replica=rep)
    return proof


def prepare_all_bulk():
    assert read_json(ROOT/'08_results/preparation_gate/report.json')['passed']
    assert int(os.environ.get('SLURM_CPUS_PER_TASK','1'))>=3
    # Three independent one-thread engines in one allocated CPU job.
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        reports=list(pool.map(prepare_one_bulk,[1,2,3]))
    assert all(r['passed'] for r in reports)
    write_json(ROOT/'08_results/prepared_bulk_nvt_v2/report.json',dict(passed=True,replicas=reports,
        note='NVT used during temporary-restraint preparation because this fix lacks virial contribution. Density is assumed, not measured. GPU NPT starts only after all restraints are removed. All prior NPT+restraint outputs are quarantined.'))
    event('all_bulk_preparation','completed')


def bulk_gate():
    from analyze import bond_frames,frames,rdf_cutoffs
    reports=[]
    for rep in [1,2,3]:
        d=ROOT/'06_runs/bulk_equilibration'/f'rep{rep}'
        assert read_json(d/'completed.json')['passed']
        identity=read_json(ROOT/'03_models/packed_bulk'/f'rep{rep}'/'identity.json')
        mon=np.loadtxt(d/'monitor.dat');late=mon[mon[:,0]>=500000]
        assert len(late)>100 and np.isfinite(late).all()
        avgT=float(late[:,1].mean());avgRho=float(late[:,2].mean())
        assert 260<avgT<340 and .8<avgRho<2.5,('Unphysical bulk state',rep,avgT,avgRho)
        a,lengths=read_data(d/'bulk.final.data');assert len(a)==1024
        li=np.array(identity['ionic_Li_atom_ids'])-1
        anion_charges=[float(a[np.array(p['atom_ids'])-1,2].sum()) for p in identity['parents'] if p['kind']=='FSI']
        assert float(a[li,2].mean())>0 and np.mean(anion_charges)<0
        last=None
        for last in bond_frames(d/'bonds.reaxff'):pass
        assert last is not None
        st,bonds=last;retention={}
        for kind in ['DOL','FSI']:
            groups=[p for p in identity['parents'] if p['kind']==kind]
            intact=0
            for p in groups:
                ids=p['atom_ids']
                heavy=[b for b in p['bonds'] if int(a[ids[b['i']]-1,1])!=2 and int(a[ids[b['j']]-1,1])!=2]
                intact+=all(bonds.get(tuple(sorted((ids[b['i']],ids[b['j']]))),0)>=.3 for b in heavy)
            retention[kind]=intact/len(groups)
            assert retention[kind]>=.95,('Bulk chemistry degraded before electrode contact',rep,kind,retention[kind])
        reports.append(dict(replica=rep,late_T_K=avgT,late_density_g_cm3=avgRho,
            final_volume_A3=float(np.prod(lengths)),charge_sum=float(a[:,2].sum()),
            mean_original_ionic_Li_q=float(a[li,2].mean()),mean_original_FSI_q=float(np.mean(anion_charges)),
            heavy_bond_graph_retention=retention,
            note='Initial screening gate; experimental liquid-structure validation remains necessary.'))
    rdf_cutoffs()
    write_json(ROOT/'08_results/bulk_gate/report.json',dict(passed=True,replicas=reports))
    for rep in [1,2,3]:assemble(rep)
    event('bulk_gate','passed')


def simulate(task,pilot=False):
    assert read_json(ROOT/'08_results/gpu_gate/report.json')['passed']
    if not pilot:assert read_json(ROOT/'08_results/pilot_gate/report.json')['passed']
    tasks=read_json(ROOT/'04_protocols'/('pilot_tasks.json' if pilot else 'tasks.json'))
    entry=tasks[task];p=read_json(ROOT/'04_protocols/protocols.json')[entry['protocol_index']]
    rep=entry['replica'];sys.path.insert(0,str(ROOT/'04_protocols'))
    from build_protocols import expression
    exp=expression(p)
    if pilot:exp=exp.replace('(step<5000000)','(step<2000000)')
    d=ROOT/'06_runs'/('pilot' if pilot else 'production')/p['name']/f'rep{rep}'
    if (d/'completed.json').exists():
        assert read_json(d/'completed.json')['passed'];return
    end=2500000 if pilot else 7000000
    text=interface_header(rep,exp)
    d.mkdir(parents=True,exist_ok=True)
    restart=[f for f in d.glob('restart.*') if f.name.split('.')[-1].isdigit()]
    if restart:
        latest=max(restart,key=lambda f:int(f.name.split('.')[-1]))
        text=text.replace(f"read_data {ROOT/'03_models/interface'/f'rep{rep}'/'initial.data'}",f'read_restart {latest}')
    else:
        text+=f'reset_timestep 0\nvelocity mobile create 300 {825000+rep*173} dist gaussian\n'
    mode='append' if restart else 'overwrite'
    text+=f'''fix NVT mobile nvt temp 300 300 10
fix_modify NVT temp TM
variable T equal c_TM
variable Q equal charge(all)
variable E2 equal v_EZ*v_EZ
variable TE equal c_TE
variable TL equal c_TL
variable VE equal vcm(electrolyte_origin,z)
variable VL equal vcm(mobile_metal_origin,z)
variable QE equal charge(electrolyte_origin)
fix MON all ave/time 100 1 100 v_T v_EZ v_E2 v_Q v_TE v_TL v_VE v_VL v_QE file monitor.dat {mode} format "%24.16g"
dump TR all custom 1000 trajectory.segment_{os.environ['SLURM_JOB_ID']}.dump id type q x y z xu yu zu vx vy vz
dump_modify TR sort id format float %.12g
fix BO all reaxff/bonds 1000 bonds.segment_{os.environ['SLURM_JOB_ID']}.reaxff
restart 50000 restart
run {end} upto
write_data final.data
write_restart final.restart
print "SEI3_STAGE_DONE"
'''
    # ave/time has an 'append filename' alternative, not a standalone append flag.
    text=text.replace(f'file monitor.dat {mode}',('append monitor.dat' if restart else 'file monitor.dat'))
    _,elapsed=execute(d,text,gpu=True)
    run_protocol=dict(p,actual_run=dict(field_duration_ps=200 if pilot else 500,
        common_relaxation_ps=50 if pilot else 200,sampling_ps=.1,
        pilot_note='200 ps covers four complete 50 ps cycles and integer cycles for 5/20 ps.' if pilot else None))
    write_json(d/'protocol.json',run_protocol)
    write_json(d/'completed.json',dict(passed=True,pilot=pilot,replica=rep,protocol=p['name'],
        elapsed_wall_seconds=elapsed,final_step=end,physical_time_ps=end*.0001,
        interface_sha256=digest(ROOT/'03_models/interface'/f'rep{rep}'/'initial.data'),
        forcefield_sha256=digest(FF),engine_sha256=digest(GPU)))
    event('pilot' if pilot else 'production','completed',replica=rep,protocol=p['name'])


def pilot_gate():
    """Accept numerical/model health; an effect is never an admission requirement."""
    from analyze import analyze_run
    reports=[]
    protocols=read_json(ROOT/'04_protocols/protocols.json')
    for entry in read_json(ROOT/'04_protocols/pilot_tasks.json'):
        p=protocols[entry['protocol_index']];rep=entry['replica']
        d=ROOT/'06_runs/pilot'/p['name']/f'rep{rep}'
        assert read_json(d/'completed.json')['passed']
        monitor=np.loadtxt(d/'monitor.dat');late=monitor[monitor[:,0]>=10000]
        assert np.isfinite(late).all() and 230<float(late[:,1].mean())<370
        assert float(late[:,1].max())<1200,'Severe thermal spike in pilot'
        assert abs(late[:,4]).max()<1.e-5
        assert late.shape[1]>=10,'Origin-resolved temperatures and drift missing'
        report=analyze_run(d,rep,pilot=True)
        assert report['all_finite'] and report['atom_count_constant']
        assert report['max_abs_charge_e']<4
        # Gross electrode collapse invalidates the spatial reference.
        assert report['max_fixed_displacement_A']<1.e-5
        assert report['maximum_median_metal_surface_drift_A']<5
        assert report['minimum_median_surface_gap_A']>10
        reports.append(report)
    write_json(ROOT/'08_results/pilot_gate/report.json',dict(passed=True,replicas=reports,
        gate='Numerical health, charge conservation and fixed-electrode integrity; no selection for positive effects.',
        limitation='A short pilot does not validate absolute reduction potentials or complete SEI growth.'))
    event('pilot_gate','passed')


def final_analysis():
    from analyze import analyze_run,aggregate
    reports=[];protocols=read_json(ROOT/'04_protocols/protocols.json')
    for entry in read_json(ROOT/'04_protocols/tasks.json'):
        p=protocols[entry['protocol_index']];rep=entry['replica']
        d=ROOT/'06_runs/production'/p['name']/f'rep{rep}'
        assert read_json(d/'completed.json')['passed']
        reports.append(analyze_run(d,rep,pilot=False))
    aggregate(reports,protocols)
    event('final_analysis','completed',runs=len(reports))


def main():
    assert os.environ.get('SLURM_JOB_ID'),'Main-server compute must be allocated by Slurm'
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['prepare','preparation_check','prepare_all_bulk','engine_gate','bulk','bulk_gate','assemble','gpu_gate','pilot','pilot_gate','production','final_analysis']);p.add_argument('--rep',type=int,default=1);p.add_argument('--task',type=int,default=0);args=p.parse_args()
    event(args.stage,'started',replica=args.rep,task=args.task)
    if args.stage=='prepare':prepare()
    elif args.stage=='preparation_check':preparation_check()
    elif args.stage=='prepare_all_bulk':prepare_all_bulk()
    elif args.stage=='bulk':bulk(args.rep)
    elif args.stage=='assemble':assemble(args.rep)
    elif args.stage=='gpu_gate':gpu_gate()
    elif args.stage=='engine_gate':engine_gate()
    elif args.stage=='bulk_gate':bulk_gate()
    elif args.stage=='pilot':simulate(args.task,pilot=True)
    elif args.stage=='production':simulate(args.task,pilot=False)
    elif args.stage=='pilot_gate':pilot_gate()
    else:final_analysis()


if __name__=='__main__':
    try:main()
    except Exception as error:
        event('pipeline','failed',arguments=sys.argv[1:],exception=repr(error))
        raise
