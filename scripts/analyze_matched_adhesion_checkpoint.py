"""Audit the actual matched slab references before reporting their rigid energy difference."""
from pathlib import Path
import hashlib
import io
import json
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.vasp import Poscar,Incar
from run_bulk_pilot import parse_static
from validate_interface_snapshot import electron_charge_from_xml
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature,require_normal_gpu_termination
import tempfile

ROOT=Path(__file__).resolve().parents[1]


def audit(root):
    bundle_dir=root/'results/server_bundles'
    catalog=json.loads((bundle_dir/'manifest_20261105T082904Z.json').read_bytes())
    selected=[r for r in catalog['archives'] if r.get('kind')=='matched_adhesion_static_reference']
    if len(selected)!=3:raise ValueError('Exactly three matched references required')
    rows={};structures={};metadata={};incars={};meshes={};paw_hashes={}
    for record in selected:
        archive=bundle_dir/record['file']
        if archive.stat().st_size!=record['bytes'] or hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Raw reference differs')
        with zipfile.ZipFile(archive) as z:
            name=next(n for n in z.namelist() if n.endswith('/completed.json'));prefix=name.rsplit('/',1)[0]+'/'
            row=json.loads(z.read(name));case=record['phase'];meta=row['metadata']
            payload=z.read(prefix+'vasprun.xml')
            if hashlib.sha256(payload).hexdigest()!=row['XML_sha256'] or electron_charge_from_xml(payload)!=0:
                raise ValueError('Quantum XML/electron contract differs')
            geometry=z.read(prefix+'POSCAR')
            provenance=json.loads(z.read(prefix+'provenance.json'))
            for filename,digest in provenance['input_sha256'].items():
                if filename!='POTCAR' and hashlib.sha256(z.read(prefix+filename)).hexdigest()!=digest:
                    raise ValueError('Executed input differs from provenance')
            executed_hash=hashlib.sha256(geometry).hexdigest()
            if executed_hash!=meta['POSCAR_sha256']:
                encoding=json.loads(z.read(prefix+'input_text_encoding.json'))
                proof=encoding['files']['POSCAR']
                reconstructed=hashlib.sha256(geometry.replace(b'\n',b'\r\n')).hexdigest()
                if (encoding['conversion']!='CRLF_to_LF_only' or encoding['POTCAR_touched'] or
                    proof['source_sha256']!=meta['POSCAR_sha256'] or proof['executed_sha256']!=executed_hash or
                    reconstructed!=meta['POSCAR_sha256']):raise ValueError('Unproven geometry encoding change')
            for species,digest in provenance['paw_sha256'].items():
                if species in paw_hashes and paw_hashes[species]!=digest:raise ValueError('Reference PAW datasets differ')
                paw_hashes[species]=digest
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp);(p/'vasprun.xml').write_bytes(payload);actual=parse_static(p)
            if abs(actual['energy_eV']-row['energy_eV'])>1e-8:raise ValueError('Energy report differs from closed SCF output')
            structures[case]=Poscar.from_str(geometry.decode()).structure
            incars[case]=dict(Incar.from_str(z.read(prefix+'INCAR').decode()));incars[case].pop('NELECT',None)
            meshes[case]=z.read(prefix+'KPOINTS')
            require_normal_gpu_termination(z.read(prefix+'OUTCAR'),z.read(prefix+'vasp.stdout'))
            tree=ET.fromstring(payload)
            def parameter(key):
                return tree.find(f"parameters//i[@name='{key}']").text.strip()
            expected=dict(NELECT=meta['NELECT'],ENMAX=incars[case]['ENCUT'],EDIFF=incars[case]['EDIFF'],ISPIN=1,NSW=0,IBRION=-1,ISIF=2)
            if (actual['ionic_steps']!=1 or any(float(parameter(k))!=v for k,v in expected.items())
                or parameter('GGA').upper()!='PE' or any(parameter(k).upper() not in {'F','FALSE','.FALSE.'}
                    for k in ('LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU'))):
                raise ValueError('Unexpected executed neutral PBE static method')
            mesh=list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))
            if mesh!=list(unshifted_gamma_mesh(meshes[case].decode())):raise ValueError('Actual k mesh differs')
            atoms=read(io.BytesIO(payload),format='vasp-xml')
            model=structures[case]
            if (atoms.get_chemical_symbols()!=[s.specie.symbol for s in model]
                or not np.allclose(atoms.cell.array,model.lattice.matrix,atol=1e-7,rtol=0)
                or max(find_mic(atoms.positions-model.cart_coords,atoms.cell,pbc=True)[1])>1e-6):
                raise ValueError('Actual static geometry differs')
            metadata[case]=meta;rows[case]=dict(energy_eV=actual['energy_eV'],max_force_eV_A=actual['max_force_eV_A'],
                source_archive=record,metadata=meta,executed_POSCAR_sha256=executed_hash,
                actual_backend_sha256=provenance['backend']['binary_sha256'],actual_XML_sha256=hashlib.sha256(payload).hexdigest(),
                actual_XML_PAW_signature=paw_signature(payload),actual_kmesh=mesh,actual_INCAR=incars[case],
                actual_geometry=model.as_dict())
    combined=structures['combined'];mapped={original:i for i,original in enumerate(metadata['combined']['original_combined_atom_indices'])}
    if set(mapped)!=set(range(len(combined))):raise ValueError('Combined atom identity mapping incomplete')
    for case in ['LiF','Li2S']:
        fragment=structures[case]
        if not np.allclose(fragment.lattice.matrix,combined.lattice.matrix,atol=1e-8,rtol=0):raise ValueError('Cell strain differs')
        if incars[case]!=incars['combined'] or meshes[case]!=meshes['combined']:raise ValueError('XC/cutoff/k/reference settings differ')
        for i,original in enumerate(metadata[case]['original_combined_atom_indices']):
            atom=combined[mapped[original]]
            if atom.specie!=fragment[i].specie or combined.lattice.get_distance_and_image(atom.frac_coords,fragment[i].frac_coords)[0]>1e-7:
                raise ValueError('Fragments do not retain matched atom identities and positions')
        counts=Counter(s.specie.symbol for s in fragment)
        if counts['Li']-2*counts['S']-counts['F']!=0:raise ValueError('A separated fragment has net formal ionic charge')
    if Counter(s.specie.symbol for s in structures['LiF'])+Counter(s.specie.symbol for s in structures['Li2S'])!=Counter(s.specie.symbol for s in combined):
        raise ValueError('Fragments do not partition the combined composition')
    indices=[i for case in ['LiF','Li2S'] for i in metadata[case]['original_combined_atom_indices']]
    if len(set(indices))!=len(combined) or len(indices)!=len(combined):raise ValueError('Fragment identity partition incomplete')
    parent_meta=metadata['combined']
    for case in ('LiF','Li2S'):
        if any(metadata[case][k]!=parent_meta[k] for k in ('source_interface_archive','source_archive_sha256','source_CONTCAR_sha256')):
            raise ValueError('Fragment lineage differs from combined source')
    parent_archive=bundle_dir/parent_meta['source_interface_archive']
    if hashlib.sha256(parent_archive.read_bytes()).hexdigest()!=parent_meta['source_archive_sha256']:
        raise ValueError('Historical interface archive differs')
    with zipfile.ZipFile(parent_archive) as z:
        prefix='campaigns/interface_pilot_v1/LiF_Li2S_101_101/'
        parent_raw=z.read(prefix+'CONTCAR')
        if (hashlib.sha256(parent_raw).hexdigest()!=parent_meta['source_CONTCAR_sha256']
            or hashlib.sha256(z.read(prefix+'POSCAR')).hexdigest()!=parent_meta['original_input_sha256']):
            raise ValueError('Historical combined source identity differs')
    parent=Poscar.from_str(parent_raw.decode()).structure
    if not np.allclose(parent.lattice.matrix,combined.lattice.matrix,atol=1e-8,rtol=0):
        raise ValueError('Historical interface cell changed')
    for original,i in mapped.items():
        atom=combined[i]
        if parent[original].specie!=atom.specie or parent.lattice.get_distance_and_image(parent[original].frac_coords,atom.frac_coords)[0]>1e-7:
            raise ValueError('Historical interface positions or atom lineage changed')
    signature={r['element']:(r['pseudopotential'],r['valence']) for r in rows['combined']['actual_XML_PAW_signature']}
    for case in ('LiF','Li2S'):
        if any(signature[r['element']]!=(r['pseudopotential'],r['valence']) for r in rows[case]['actual_XML_PAW_signature']):
            raise ValueError('Actual fragment XML PAWs differ')
    area=float(np.linalg.norm(np.cross(*combined.lattice.matrix[:2])))
    if any(abs(meta['area_A2']-area)>1e-8 for meta in metadata.values()):raise ValueError('Reference area differs')
    energy=rows['LiF']['energy_eV']+rows['Li2S']['energy_eV']-rows['combined']['energy_eV']
    return dict(rigid_matched_energy_difference_eV=energy,area_A2=area,
        rigid_work_of_adhesion_pilot_J_m2=energy/area*16.02176634,interfaces_separated=1,
        records=rows,matched_geometry_XC_k_cell_charge_identity_audited=True,
        cutoff_layer_vacuum_convergence_complete=False,fully_relaxed_DFT_minimum=False,
        thermodynamic_interface_energy_J_m2=None,fracture_toughness=None,training_admitted=False,
        production_MD_admitted=False,scope='Specified strained coherent slab and fixed fragment coordinates')


def main():
    report=audit(ROOT)
    area=report['area_A2'];energy=report['rigid_matched_energy_difference_eV']
    out=ROOT/'results/matched_adhesion_v1';out.mkdir(exist_ok=True)
    (out/'analysis.json').write_text(json.dumps(report,indent=2))
    lines=['# 匹配参考的固定构型分离功试算','',
        f"同晶胞、同k点和XC/PAW、同原子身份及冻结位置的三个中性参考，得到 EA+EB−EAB={energy:.8f} eV；面积{area:.8f} Å²，对应一个界面的固定构型分离功试算{report['rigid_work_of_adhesion_pilot_J_m2']:.6f} J/m²。",'',
        '已核对三份XML的闭合SCF、电子中性、哈希、元素/原子身份分区、晶格应变和实际设置。组合构型的全原子最大残余力约0.721 eV/Å，分离片段未再弛豫；没有宣称完全DFT极小值。','',
        '截断能、层厚和真空的分离功收敛仍未完成。本值保留为固定构型试算，不作为热力学界面能、损伤耗散或断裂韧性，也不用于最佳比例排名。']
    (out/'analysis.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Matched neutral fragment audit passed; rigid pilot J/m2',report['rigid_work_of_adhesion_pilot_J_m2'])


if __name__=='__main__':main()
