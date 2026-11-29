"""Freeze five fresh local-direction calls on an actual escaped alpha endpoint."""
from pathlib import Path
import hashlib,io,json,zipfile
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    audit_path=ROOT/'results/nitride_escape_raw_audits/20261107T191217Z/analysis.json';a=json.loads(audit_path.read_bytes())
    branch=next(r for r in a['branches'] if r['branch']=='plus_escape')
    source=ROOT/'deployment/Li3N_escape_negative_endpoint_v1';config=json.loads((source/'manifest.json').read_bytes())
    if not a['all_branches_closed'] or not branch['strict_force_gate_passed'] or not branch['actual_raw_relaxation_audited'] or sha(source/'manifest.json')!=a['package_manifest_sha256']:raise ValueError('Closed actual escaped endpoint required')
    for name,digest in config['files'].items():
        if sha(source/name)!=digest:raise ValueError('Source escaped package changed')
    archives=list((ROOT/'results/dedicated_checkpoints').glob('*/'+a['source_checkpoint']['local_file']))
    if len(archives)!=1 or sha(archives[0])!=a['source_checkpoint']['sha256']:raise ValueError('Source quantum archive changed')
    with zipfile.ZipFile(archives[0]) as z:data=z.read('queue/'+a['job']+'/plus_escape_raw.zip')
    if hashlib.sha256(data).hexdigest()!=branch['raw_archive_sha256']:raise ValueError('Escaped raw leaf changed')
    out=ROOT/'deployment/Li3N_escaped_direction_probe_v1';out.mkdir(exist_ok=False)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        xml=z.read('vasprun.xml');(out/'source_escape.xml').write_bytes(xml)
        if hashlib.sha256(xml).hexdigest()!=branch['XML_sha256']:raise ValueError('Escaped XML changed')
        inc=Incar.from_str(z.read('INCAR').decode());mesh=z.read('KPOINTS')
    atoms=read(out/'source_escape.xml',format='vasp-xml');direction=np.asarray(config['metadata']['direction_max_atom_normalized'])
    if len(atoms)!=31 or direction.shape!=(31,3) or abs(np.linalg.norm(direction,axis=1).max()-1)>1e-10 or np.linalg.norm(direction.mean(axis=0))>1e-10:raise ValueError('Actual original negative-direction geometry/order differs')
    inc.update(IBRION=-1,NSW=0,ISIF=2,ISYM=0,EDIFF=1e-9,NELM=240,NELECT=110,ENCUT=950,LWAVE=False,LCHARG=False)
    records=[]
    for label,amplitude in [('center',0.),('minus0075',-.0075),('plus0075',.0075),('minus015',-.015),('plus015',.015)]:
        leaf=out/label;leaf.mkdir();current=atoms.copy();current.calc=None;current.positions=atoms.positions+amplitude*direction
        write(leaf/'POSCAR',current,format='vasp',direct=True,sort=False);inc.write_file(leaf/'INCAR');(leaf/'KPOINTS').write_bytes(mesh);normalize_vasp_text_inputs(leaf)
        records.append(dict(endpoint=label,folder=label,NELECT=110,amplitude_A=amplitude))
    alias='queue_Li3N_escaped_direction_probe_v1.py';worker=ROOT/'deployment/Li2S_size_remaining_v2/queue_Li2S_size_remaining_v2.py';(out/alias).write_bytes(worker.read_bytes())
    meta=dict(phase='alpha_Li3N',case=out.name,atoms=31,charge_e=-1,NELECT=110,expected_paw_valence=dict(Li=3,N=5),ENCUT_eV=950,kmesh=[4,4,3],source_escape_audit=audit_path.relative_to(ROOT).as_posix(),source_escape_audit_sha256=sha(audit_path),source_branch='plus_escape',source_XML_sha256=branch['XML_sha256'],source_energy_eV=branch['energy_eV'],source_force_eV_A=branch['max_force_eV_A'],source_escape_package_manifest_sha256=a['package_manifest_sha256'],direction_max_atom_normalized=direction.tolist(),direction_definition=config['metadata']['direction_definition'],probe_amplitudes_A=[.0075,.015],scope='One prior negative direction at the actual escaped charged endpoint; neither full Hessian nor paired vacancy hop/barrier or absolute conductivity')
    manifest=dict(metadata=meta,records=records,calculation_kind='static_single_point',PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=config['expected_PAW_sha256'],required_GPU_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print(json.dumps(dict(package=out.name,new_static_calls=5,source_branch='plus_escape',source_force_eV_A=branch['max_force_eV_A'])))
if __name__=='__main__':main()
