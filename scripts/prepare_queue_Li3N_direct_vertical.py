"""Adaptive longer-hop candidate after the high axial vacancy-site energy observation."""
from pathlib import Path
import hashlib
import json
import subprocess
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.vasp import Incar,Poscar
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]


def main():
    network=next(r for r in json.loads((ROOT/'results/Li_hop_networks_v1/networks.json').read_text())['phases'] if r['phase']=='Li3N')
    record=network['source_archive'];archive=ROOT/'results/server_bundles'/record['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Parent changed')
    with zipfile.ZipFile(archive) as z:payload=z.read('campaigns/bulk_pilot_v1/Li3N/relax/CONTCAR')
    if hashlib.sha256(payload).hexdigest()!=network['source_CONTCAR_sha256']:raise ValueError('Parent geometry changed')
    parent=Structure.from_str(payload.decode(),fmt='poscar')
    orbits=SpacegroupAnalyzer(parent,symprec=.001).get_symmetry_dataset().equivalent_atoms
    lithium=[i for i,s in enumerate(parent) if s.specie.symbol=='Li']
    basal=max(set(orbits[i] for i in lithium),key=lambda g:sum(orbits[i]==g for i in lithium))
    candidates=[]
    for shell in network['shells']:
        for edge in shell['new_edges']:
            i,j,image=edge['initial_primitive_site'],edge['final_primitive_site'],edge['image']
            vector=parent.lattice.get_cartesian_coords(parent[j].frac_coords+np.array(image)-parent[i].frac_coords)
            if i==j and orbits[i]==basal and np.linalg.norm(vector[:2])<1e-6 and abs(vector[2])>.1:
                candidates.append((np.linalg.norm(vector),i,vector,edge))
    distance,site,vector,edge=min(candidates,key=lambda r:r[0])
    parent.add_site_property('primitive_site',list(range(len(parent))))
    perfect=parent.copy();perfect.make_supercell([2,2,2])
    vacancy=next(i for i,s in enumerate(perfect) if s.properties['primitive_site']==site)
    target=perfect[vacancy].frac_coords+perfect.lattice.get_fractional_coords(vector)
    matches=[]
    for i,s in enumerate(perfect):
        if s.properties['primitive_site']==site:
            d,image=perfect.lattice.get_distance_and_image(target,s.frac_coords);matches.append((d,i,image))
    mismatch,moving,image=min(matches,key=lambda r:r[0])
    if mismatch>1e-6 or moving==vacancy:raise ValueError('Unresolved direct vertical hop')
    initial=perfect.copy();final=perfect.copy();final.replace(moving,'Li',perfect[vacancy].frac_coords-image)
    actual=perfect.lattice.get_cartesian_coords(final[moving].frac_coords-perfect[moving].frac_coords)
    if not np.allclose(actual,-vector,atol=1e-7):raise ValueError('Wrong unwrapped path direction')
    initial.remove_sites([vacancy]);final.remove_sites([vacancy])
    out=ROOT/'deployment/Li3N_direct_basal_vertical_v1';out.mkdir(exist_ok=False)
    Poscar(perfect).write_file(out/'perfect_reference_POSCAR');records=[]
    source=ROOT/'campaigns/transport_endpoints_v2/Li3N_VLi_minus1/initial'
    for label,structure,expected in [('initial',initial,vacancy),('final',final,moving)]:
        folder=out/label;folder.mkdir();Poscar(structure).write_file(folder/'POSCAR')
        audit=identify_vacancy(perfect,Structure.from_file(folder/'POSCAR'))
        if audit['vacancy_site_in_pristine']!=expected:raise ValueError('Vacancy input identity differs')
        incar=Incar.from_file(source/'INCAR');incar.update(EDIFF=1e-8,EDIFFG=-.003,NSW=220,NCORE=1,NPAR=1,KPAR=1)
        if incar['NELECT']!=110:raise ValueError('Wrong charge contract')
        incar.write_file(folder/'INCAR');(folder/'KPOINTS').write_bytes((source/'KPOINTS').read_bytes())
        records.append(dict(endpoint=label,folder=label,NELECT=110,input_vacancy_audit=audit))
    for path in out.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=out.name,phase='Li3N',atoms=31,charge_e=-1,NELECT=110,
        expected_paw_valence={'Li':3,'N':5},supercell=[2,2,2],ENCUT_eV=950,kmesh=[4,4,3],
        vacancy_site_in_perfect=vacancy,final_vacancy_site_in_perfect=moving,moving_atom_after_removal=moving-(moving>vacancy),
        hop_distance_A=float(distance),moving_displacement_A=actual.tolist(),primitive_edge=edge,
        same_symmetry_orbit=True,parent_CONTCAR_sha256=network['source_CONTCAR_sha256'],
        scope='Longer basal-to-basal interlayer candidate; path must be tested, geometric first-percolating radius is not kinetic completeness',
        ionic_conductivity_S_cm=None,production_transport_admitted=False)
    config=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',force_acceptance_eV_A=.005,
        files={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    host='compute@<GPU_NODE_V100>';root='<V100_ROOT>/sei_inverse_design';job='Li3N_direct_vertical_endpoints_V100_v1_20261105'
    options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    subprocess.run(['scp',*options,'-r',str(out),host+':'+root+'/deployment/'],check=True)
    alias=root+'/scripts/queue_Li3N_direct_vertical_v1.py'
    subprocess.run(['scp',*options,str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    command=(f'cd {root} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/v100_portable_v1_20261105/bin/python {alias} --project {root} --job {job} --package {out.name} '
        f'--host-kind v100 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh',*options,host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/Li3N_direct_vertical_submission.json').write_text(json.dumps(dict(job=job,GPU=0,
        metadata=metadata,package_manifest_sha256=hashlib.sha256((out/'manifest.json').read_bytes()).hexdigest(),
        waits_for_Li2S_size_GPU_lock=True,observation=result.stdout),indent=2))
    print(json.dumps(dict(job=job,distance_A=float(distance),vacancy_sites=[vacancy,moving])))


if __name__=='__main__':main()
