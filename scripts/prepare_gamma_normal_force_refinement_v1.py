"""Target the observed normal-strain reciprocity errors, preserving the first 24 points."""
from pathlib import Path
import ast,copy,hashlib,json,zipfile
from pymatgen.io.vasp import Incar
ROOT=Path(__file__).resolve().parents[1]
CASE='gamma_normal_force_refinement_GPU_v1'
def sha(payload):return hashlib.sha256(payload).hexdigest()

def main():
    audit_path=ROOT/'results/gamma_all24_closed_points_full_raw_audit_v1.json';audit=json.loads(audit_path.read_bytes())
    old=ROOT/'deployment/gamma_phosphate_finite_strain_GPU_v1';original=json.loads((old/'manifest.json').read_bytes())
    if not audit['full_24_points_verified'] or audit['elastic_properties_admitted'] or audit['package_manifest_sha256']!=sha((old/'manifest.json').read_bytes()):raise ValueError('Require the actual rejected but completely raw-audited source')
    if audit['tensor']['maximum_asymmetry_GPa']<=original['tensor_asymmetry_limit_GPa']:raise ValueError('No observed reciprocity error to repair')
    normal=[p['index'] for p in original['points'] if p['component']<3]
    if normal!=[0,1,2,3,4,5,12,13,14,15,16,17]:raise ValueError('Unexpected normal strain ordering')
    out=ROOT/'deployment'/CASE;out.mkdir(exist_ok=False);points=copy.deepcopy(original['points'])
    for name,digest in original['files'].items():
        payload=(old/name).read_bytes()
        if sha(payload)!=digest:raise ValueError('Original frozen scientific package differs')
        (out/name).write_bytes(payload)
    for index in normal:
        source=next(v for v in audit['raw_evidence'] if v['index']==index);archive=ROOT/source['archive']
        if sha(archive.read_bytes())!=source['archive_sha256']:raise ValueError('Closed strain archive differs')
        prefix=f'campaigns/gamma_phosphate_finite_strain_GPU_v1/point_{index:02d}/job_{source["source_job"]}/'
        with zipfile.ZipFile(archive) as z:payload=z.read(prefix+'relax/CONTCAR')
        if sha(payload)!=source['CONTCAR_sha256']:raise ValueError('Source strained actual CONTCAR differs')
        name=f'point_{index:02d}_closed_seed_POSCAR';(out/name).write_bytes(payload)
        points[index].update(POSCAR_file=name,source_closed_work=prefix.rstrip('/'),source_CONTCAR_sha256=sha(payload),source_XML_sha256=source['XML_sha256'])
    inc=Incar.from_file(old/'INCAR');inc.update(EDIFF=1e-9,EDIFFG=-.0001,NSW=400)
    (out/'INCAR').write_bytes(inc.get_str().encode())
    (out/'source_all24_raw_audit.json').write_bytes(audit_path.read_bytes())
    driver=(ROOT/'scripts/run_main_finite_strain_GPU_point_v3.py').read_text(encoding='utf-8-sig')
    changes={
        "choices=['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1']":"choices=['gamma_normal_force_refinement_GPU_v1']",
        "if point['index']!=args.index:raise ValueError('Wrong immutable point index')":"if point['index']!=args.index or args.index not in config['normal_refinement_indices']:raise ValueError('Only explicitly selected normal strains may run')",
        "if not np.allclose(initial.get_scaled_positions(wrap=False),parent.get_scaled_positions(wrap=False),atol=1e-8,rtol=0):raise ValueError('Initial fractional geometry differs')":"source=ROOT/point['source_closed_work']\n    if sha(source/'relax/CONTCAR')!=point['source_CONTCAR_sha256'] or sha(source/'relax/vasprun.xml')!=point['source_XML_sha256'] or sha(package/point['POSCAR_file'])!=point['source_CONTCAR_sha256']:raise ValueError('Actual closed strained seed lineage differs')"
    }
    for before,after in changes.items():
        if driver.count(before)!=1:raise ValueError('Unexpected original driver context')
        driver=driver.replace(before,after)
    payload=driver.replace('\r\n','\n').encode();ast.parse(payload)
    (out/'run_gamma_normal_force_refinement_GPU_v1.py').write_bytes(payload)
    (ROOT/'scripts/run_gamma_normal_force_refinement_GPU_v1.py').write_bytes(payload)
    for name in ['queue_dedicated_DFT_parity.py']:(out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    config=copy.deepcopy(original);config.update(case=CASE,points=points,normal_refinement_indices=normal,force_limit_eV_A=.0001,
        source_raw_audit_sha256=sha(audit_path.read_bytes()),source_case='gamma_phosphate_finite_strain_GPU_v1',
        source_rejection='Normal C12/C13/C23 reciprocity errors exceed frozen0.1GPa limit',
        reused_original_shear_indices=[p['index'] for p in points if p['component']>=3],
        source_source_24_points_preserved=True,changed_ENCUT_or_kmesh=False,undeformed_parent_reoptimized=False,
        scope='Twelve tighter normal strains seeded from their actual closed CONTCAR; original twelve shear samples retained. Must revalidate combined full24 tensor and unchanged reciprocity/range/Born gates.',
        files={p.name:sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    result=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),new_normal_point_indices=normal,reused_shear_point_indices=config['reused_original_shear_indices'],source_raw_audit_sha256=config['source_raw_audit_sha256'],force_limit_eV_A=.0001,unchanged_tensor_asymmetry_limit_GPa=.1,ENCUT_eV=1050,kmesh=[8,7,4],submitted=False)
    (ROOT/'results/gamma_normal_force_refinement_preparation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))

if __name__=='__main__':main()
