"""Freeze fresh precision controls on the audited carbonate class-2 path."""
import io
import json
from pathlib import Path
import zipfile

from ase.io import read, write
from pymatgen.io.vasp import Incar, Kpoints

from audit_carbonate_NEB_terminal_v1 import audit
from collect_carbonate_NEB_terminal_v1 import ROOT, sha


def main():
    job = 194979
    evidence = ROOT/'results/carbonate_NEB_terminal_raw_evidence/job194979_archive195763'
    receipt_path = evidence/'collection_receipt.json'
    receipt = json.loads(receipt_path.read_bytes())
    audit_path = ROOT/'results/carbonate_class2_NEB_actual_raw_audit_v1.json'
    accepted = audit(job, receipt_path)
    if accepted != json.loads(audit_path.read_bytes()) or not accepted['full_path_raw_accepted']:
        raise ValueError('Carbonate raw audit cannot be reconstructed')
    prefix = 'campaigns/charged_NEB_v2/Li2CO3_class2_VLi_minus1/job_194979/'
    with zipfile.ZipFile(ROOT/receipt['local_file']) as archive:
        trajectory = archive.read(prefix+'climb.traj')
        images = read(io.BytesIO(trajectory),format='traj',index='-7:')
        peak = max(range(len(images)),key=lambda i:images[i].get_potential_energy())
        if accepted['sampled_profile']['highest_sampled_image_indices'] != [peak] or peak in {0,6}:
            raise ValueError('Unique interior sampled maximum required')
        proof = next(row for row in accepted['raw_quantum_checks'] if row.get('image')==peak)
        member = prefix+f"image{peak:02d}/call_{proof['call']:05d}.zip"
        payload = archive.read(member)
        if sha(payload) != proof['raw_archive_sha256']:
            raise ValueError('Peak raw call changed')
        provenance = json.loads(archive.read(prefix+'provenance.json'))
    with zipfile.ZipFile(io.BytesIO(payload)) as raw:
        template = Incar.from_str(raw.read('INCAR').decode())
    out = ROOT/'deployment/carbonate_class2_frozen_checks_GPU_v1'
    out.mkdir(exist_ok=False)
    (out/'source_climb.traj').write_bytes(trajectory)
    records = []
    settings = [('reference',1050,[3,3,2]),('cut1150',1150,[3,3,2]),('kfine',1050,[4,4,3])]
    for label, cutoff, mesh in settings:
        for geometry, index in [('initial',0),('saddle',peak)]:
            leaf = out/(label+'_'+geometry)
            leaf.mkdir()
            atoms = images[index].copy()
            atoms.calc = None
            write(leaf/'POSCAR', atoms, format='vasp', direct=True, sort=False)
            incar = Incar(dict(template))
            incar.update(ENCUT=cutoff, EDIFF=1e-8, ISTART=0, ICHARG=2, ISIF=2,
                         LWAVE=False, LCHARG=False, NCORE=1, KPAR=1)
            (leaf/'INCAR').write_bytes(incar.get_str().encode())
            (leaf/'KPOINTS').write_bytes(str(Kpoints.gamma_automatic(mesh)).encode())
            records.append(dict(folder=leaf.name, setting=label, geometry=geometry, image_index=index,
                                ENCUT_eV=cutoff, kmesh=mesh))
    manifest = dict(case=out.name, calculation_kind='static_path_convergence', source_job=job,
                    source_archive_sha256=receipt['sha256'], source_audit_sha256=sha(audit_path.read_bytes()),
                    source_trajectory_sha256=sha(trajectory), reference_pilot_barrier_eV=accepted['forward_barrier_eV'],
                    atoms=95, charge_e=-1, NELECT=446, EDIFF_eV=1e-8, frozen_difference_target_eV=.001,
                    expected_PAW_sha256=provenance['PAW_sha256'],
                    required_GPU_binary_sha256=provenance['GPU_backend']['binary_sha256'],
                    records=records, reoptimized_path=False, size_convergence=False, production_transport_admitted=False,
                    files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    data = json.dumps(manifest,indent=2).encode()
    (out/'manifest.json').write_bytes(data)
    print(json.dumps(dict(package=out.name,manifest_sha256=sha(data),calls=len(records),peak=peak)))


if __name__=='__main__':
    main()
