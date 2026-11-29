"""Start a new oxide NEB only at its exact strictly audited neutral parent."""
from pathlib import Path
import json,hashlib,subprocess,zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]
SOURCE='Li2O_strict_parent_endpoints_P40_v1_20261106'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source_package=ROOT/'deployment/Li2O_strict_parent_endpoints_v1';source_manifest=json.loads((source_package/'manifest.json').read_text());meta=source_manifest['metadata']
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'));parent=json.loads((ROOT/registry['strict_bulk_GPU_native_audits']['Li2O']).read_text())
    if meta['parent_CONTCAR_sha256']!=parent['parent_CONTCAR_sha256'] or not parent['strict_parent_geometry_passed']:raise ValueError('Not the actual strict neutral elastic parent')
    perfect=Structure.from_file(source_package/'perfect_reference_POSCAR');dataset=SpacegroupAnalyzer(perfect,symprec=1e-5).get_symmetry_dataset()
    if dataset.equivalent_atoms[meta['vacancy_site_in_perfect']]!=dataset.equivalent_atoms[meta['final_vacancy_site_in_perfect']]:raise ValueError('Expected equivalent pristine Li vacancy sites')
    output=ROOT/'deployment/Li2O_strict_parent_NEB_P40_v1';output.mkdir(exist_ok=False);rows={};atoms=[];provenances=[]
    for label in ['initial','final']:
        pointer=json.loads((ROOT/('results/Li2O_strict_'+label+'_raw_audit_latest_stdout.json')).read_text());folder=ROOT/pointer['output']/SOURCE
        a=json.loads((folder/'audit.json').read_text());provenance=json.loads((folder/'provenance.json').read_text());provenances.append(provenance)
        if not a['endpoint_accepted'] or a['max_force_eV_A']>.005 or a['charge_e']!=-1 or a['NELECT']!=94 or provenance['package']!=source_manifest:raise ValueError('Strict actual endpoint contract failed')
        if sha(folder/(label+'_raw.zip'))!=a['raw_archive_sha256']:raise ValueError('Endpoint raw bytes differ')
        row=next(r for r in json.loads((folder/'partial_result.json').read_text())['results'] if r['endpoint']==label);leaf=output/label;leaf.mkdir()
        with zipfile.ZipFile(folder/(label+'_raw.zip')) as z:
            for name in ['CONTCAR','vasprun.xml','INCAR','KPOINTS','POSCAR']:(leaf/name).write_bytes(z.read(name))
        if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Endpoint output binding changed')
        actual=read(leaf/'vasprun.xml',format='vasp-xml');final=read(leaf/'CONTCAR',format='vasp');_,distance=find_mic(actual.positions-final.positions,actual.cell,pbc=True)
        if len(actual)!=23 or actual.get_chemical_symbols()!=final.get_chemical_symbols() or max(distance)>1e-6 or not np.allclose(actual.cell.array,final.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual final force geometry differs')
        if abs(actual.get_potential_energy()-a['energy_eV'])>1e-7:raise ValueError('Endpoint energy differs')
        if a['actual_vacancy_audit']['vacancy_site_in_pristine']!=meta['vacancy_site_in_perfect' if label=='initial' else 'final_vacancy_site_in_perfect']:raise ValueError('Vacancy identity changed')
        atoms.append(actual);rows[label]=dict(endpoint_accepted=True,XML_sha256=a['XML_sha256'],CONTCAR_sha256=row['CONTCAR_sha256'],actual_vacancy=a['actual_vacancy_audit'],max_force_eV_A=a['max_force_eV_A'],source_audit= (folder/'audit.json').relative_to(ROOT).as_posix(),source_audit_sha256=sha(folder/'audit.json'))
    if provenances[0]['PAW_sha256']!=provenances[1]['PAW_sha256'] or not np.allclose(atoms[0].cell.array,atoms[1].cell.array,atol=1e-7,rtol=0) or atoms[0].get_chemical_symbols()!=atoms[1].get_chemical_symbols():raise ValueError('Paired physical identities differ')
    energies=[float(a.get_potential_energy()) for a in atoms];delta=energies[1]-energies[0]
    if abs(delta)>.0005:raise ValueError('Equivalent strict minima energy mismatch exceeds0.5meV')
    audit=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=rows,endpoint_energies_eV=energies,signed_final_minus_initial_eV=delta,equal_endpoint_energies_required=True,endpoint_equality_tolerance_eV=.0005,
               neutral_parent_scope='exact strict neutral Li2O elastic parent, not the legacy0.0775GPa parent',quantum_geometry_identity_verified=True,production_transport_admitted=False)
    (output/'audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    package=dict(case='Li2O_strict_parent_VLi_minus1',metadata=meta,source_pending_hold_required=False,PAW_sha256=provenances[0]['PAW_sha256'],intermediate_images=5,
                 scientific_scope='New strict-parent23atom charged-vacancy NEB; no old barrier transferred; winding/numerics/size/network/conductivity remain unverified',files={p.relative_to(output).as_posix():sha(p) for p in output.rglob('*') if p.is_file()})
    (output/'manifest.json').write_text(json.dumps(package,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li2O_strict_parent_NEB_P40_v1_20261107';alias='queue_Li2O_strict_parent_NEB_v1.py'
    raw=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{output.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if raw.strip():raise ValueError('Other-task Slurm allocation present; inspect resources')
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(output),host+':'+remote+'/deployment/'],check=True)
    worker=ROOT/'scripts/queue_dedicated_pair_NEB_v3.py';subprocess.run(['scp','-o','BatchMode=yes',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {output.name} --host-kind p40 --gpu 0 --ediff 1e-8 --climb-fmax .04 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=0,package_manifest_sha256=sha(output/'manifest.json'),worker_sha256=sha(worker),EDIFF_eV=1e-8,climb_fmax_eV_A=.04,paired_audit=audit,CPU_scientific_fallback=False)
    (ROOT/'results/Li2O_strict_parent_NEB_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(dict(job=job,GPU=0,signed_endpoint_energy_difference_eV=delta,endpoint_forces_eV_A=[r['max_force_eV_A'] for r in rows.values()],strict_parent_CONTCAR_sha256=meta['parent_CONTCAR_sha256'])))


if __name__=='__main__':main()
