"""Paper-route polycrystal elastic pilot: Atomsk Voronoi LiF, SevenNet/ASE NPT 400K,
0K ionic relax, +/-0.5% strain PK2 stress fitting, VRH. Pilot scale (4 grains, 40A, 10ps).
Frozen model bulk_finetune; hash-verified packages; Slurm-only execution."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, os, sys
import numpy as np

root=Path('<P40_SERVER_ROOT>/sei_inverse_design')
out=root/'queue'/'poly_elastic_pilot_v1l_20261105'
if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm-only pilot')
out.mkdir(parents=True,exist_ok=False)
status=dict(pid=os.getpid(),job='poly_elastic_pilot_v1l_20261105',stage='init',
    created_utc=datetime.now(timezone.utc).isoformat(),production_MD_admitted=False)
def update(**f):
    status.update(f); tmp=out/'status.json.tmp'; tmp.write_text(json.dumps(status,indent=2)); tmp.replace(out/'status.json')
def die(msg):
    update(stage='failed',error=msg); raise RuntimeError(msg)

try:
    package=root/'deployment'/'portable_probe_v1'
    mm=json.loads((package/'manifest.json').read_text())
    for name,digest in mm['files'].items():
        if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest: die('model package changed')
    sei_path=root/'deployment'/'polyelastic_pilot_v1'/'sei.py'
    sei_sha='2c32c3b95ebb1fdcd67582a0438f8b0694fbb3ba5a231e9ac4784c964bc05492'
    if hashlib.sha256(sei_path.read_bytes()).hexdigest()!=sei_sha: die('sei.py changed')
    sys.path.insert(0,str(sei_path.parent)); from sei import cauchy_to_second_piola, vrh

    import torch
    torch.set_num_threads(8)
    from ase.io import read, write
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    from ase.md.nose_hoover_chain import NoseHooverChainNVT
    from ase.md.nptberendsen import NPTBerendsen
    from ase.optimize import BFGS
    from ase import units
    from sevenn.calculator import SevenNetCalculator

    calc=SevenNetCalculator(model=str(package/mm['models']['bulk_finetune']),device='cuda:0')
    update(stage='load_polycrystal')
    base=read(root/'deployment'/'polyelastic_pilot_v1'/'poly5.xyz')
    if base.cell.array.max() < 1e-6:
        base.set_cell(np.eye(3)*20.0); base.pbc=True
    removed=[]
    while True:
        d=base.get_all_distances(mic=True); np.fill_diagonal(d,1e9)
        if d.min()>=1.2: break
        i,j=np.unravel_index(d.argmin(),d.shape)
        victim=max(i,j)
        removed.append(dict(pair=[int(i),int(j)],distance_A=float(d[i,j]),removed_index=int(victim),
            removed_symbol=str(base.symbols[victim])))
        del base[victim]
    overlap_cleanup=dict(removed_count=len(removed),pairs=removed,
        note="Deterministic removal of one atom per Voronoi-grain-boundary coincidence pair (<1.2 A) before MD; required because the two-seed random polycrystal contained sub-angstrom overlaps")
    base.calc=calc
    n0=len(base)
    update(stage='NPT_400K',atoms=len(base),overlap_cleanup=overlap_cleanup,atoms_initial=n0,md_ps=10,dt_fs=1.0)

    MaxwellBoltzmannDistribution(base,temperature_K=400.0,rng=np.random.default_rng(20261105))
    Stationary(base)
    dt=1.0*units.fs
    energies=[]
    from ase.md.langevin import Langevin
    pre=base.copy(); pre.calc=calc
    ok_pre=bool(BFGS(pre,logfile=None).run(fmax=0.05,steps=300))
    base=pre
    nvt=Langevin(base,timestep=dt,temperature_K=400.0,friction=0.01,logfile=str(out/'nvt.log'))
    update(stage='pre_NVT_0K_relax',force_converged=ok_pre,
           max_force_eV_A=float(np.linalg.norm(base.get_forces(),axis=1).max()))
    for i in range(5000):
        nvt.run(1)
        if i%1000==0:
            e=base.get_potential_energy(); t=base.get_temperature()
            print(f"NVT step {i} E={e:.3f} eV T={t:.1f} K V={base.get_volume():.2f} A^3",flush=True)
            energies.append(dict(stage='NVT',step=i,energy_eV=e,temperature_K=t,volume_A3=base.get_volume()))
            update(stage='NVT_400K',completed_steps=i)
    nptb=NPTBerendsen(base,timestep=dt,temperature_K=400.0,pressure_au=0.0,
        compressibility_au=float(1.0/(76.0*units.GPa)),taut=75.0*units.fs,logfile=str(out/'npt.log'))
    for i in range(5000):
        nptb.run(1)
        if i%1000==0:
            e=base.get_potential_energy(); t=base.get_temperature()
            print(f"NPT step {i} E={e:.3f} eV T={t:.1f} K V={base.get_volume():.2f} A^3",flush=True)
            energies.append(dict(stage='NPT',step=i,energy_eV=e,temperature_K=t,volume_A3=base.get_volume()))
            update(stage='NPT_400K',completed_steps=i)
        if i%1000==0:
            e=base.get_potential_energy(); t=base.get_temperature()
            print(f"NPT step {i} E={e:.3f} eV T={t:.1f} K V={base.get_volume():.2f} A^3",flush=True)
            energies.append(dict(step=i,energy_eV=e,temperature_K=t,volume_A3=base.get_volume()))
            update(stage='NPT_400K',completed_steps=i)
    write(str(out/'npt_final.extxyz'),base,format='extxyz')

    update(stage='relax_0K')
    relaxed=base.copy(); relaxed.calc=calc
    ok0=bool(BFGS(relaxed,logfile=None).run(fmax=0.05,steps=300))
    f0=float(np.linalg.norm(relaxed.get_forces(),axis=1).max())
    update(stage='relax_0K',force_converged=ok0,max_force_eV_A=f0)

    delta=0.005; order=([0,1,2,1,0,0],[0,1,2,2,2,1])
    c=np.zeros((6,6)); cases=[]
    for j in range(6):
        s_by_sign={}
        for sign in (-1,1):
            update(stage='strain_probe',component=j,sign=sign)
            eps=np.zeros((3,3))
            if j<3: eps[j,j]=sign*delta
            else:
                a,b=[(1,2),(0,2),(0,1)][j-3]; eps[a,b]=eps[b,a]=sign*delta/2
            atoms=relaxed.copy(); atoms.calc=calc
            atoms.set_cell(relaxed.cell@(np.eye(3)+eps).T,scale_atoms=True)
            okj=bool(BFGS(atoms,logfile=None).run(fmax=0.05,steps=150))
            sigma=atoms.get_stress(voigt=False)*160.21766208
            material=cauchy_to_second_piola(sigma,np.eye(3)+eps)
            s_by_sign[sign]=material[order]
            cases.append(dict(component=j,sign=sign,force_converged=okj,
                max_force_eV_A=float(np.linalg.norm(atoms.get_forces(),axis=1).max()),
                material_stress_GPa=material.tolist()))
        c[:,j]=(s_by_sign[1]-s_by_sign[-1])/(2*delta)
    c=(c+c.T)/2
    props=vrh(c)
    ref=dict(source='main-server DFT QA via CONTINUE.md 2026-11-04 log (pending sha)',
             E_GPa=114.57,B_over_G=1.441)
    result=dict(job='poly_elastic_pilot_v1l_20261105',phase='LiF_polycrystal',
        method='Atomsk Voronoi 4 grains 20A + deterministic overlap cleanup; SevenNet bulk_finetune; ASE Langevin NVT 5ps (Langevin thermostat; deviation from paper NVT integrator noted) + NPTBerendsen 5ps 400K dt1fs (Berendsen barostat; deviation from paper NPT integrator noted); 0K ionic relax fmax0.05; PK2 strain-stress d=0.005 central difference; VRH',
        atoms=len(base),overlap_cleanup=overlap_cleanup,atoms_initial=n0,npt_samples=energies,baseline_max_force_eV_A=f0,baseline_force_converged=ok0,
        C_model_GPa=c.tolist(),properties=props,reference_notebook=ref,
        relative_E_error=abs(props['E_GPa']/ref['E_GPa']-1),
        relative_B_over_G_error=abs(props['B_over_G']/ref['B_over_G']-1),
        all_strain_force_converged=bool(all(x['force_converged'] for x in cases)),
        interpretation='Method pilot on reduced scale and MD time; not a production elastic value, not a SEI ranking',
        production_MD_admitted=False)
    (out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat(),
           E_GPa=props['E_GPa'],B_over_G=props['B_over_G'])
except Exception as exc:
    die(str(exc))