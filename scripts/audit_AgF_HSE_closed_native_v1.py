"""Reaudit closed historical HSE stages and extract nonzero-force reference frames."""
from pathlib import Path
import hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read,write
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from native_elastic_contract import read_native_tensor
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 receipt_path=ROOT/'results/AgF_HSE_closed_raw_evidence/archive195594/collection_receipt.json';receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file']
 if not receipt['transfer_SHA_and_length_verified'] or receipt['source_job']!=194775 or receipt['licensed_payload_included'] or archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Actual terminal HSE archive binding differs')
 out=ROOT/'results/AgF_HSE_closed_raw_audit_v1';
 if (out/'analysis.json').exists():raise ValueError('Existing verified audit must not be overwritten')
 out.mkdir(exist_ok=True);stages=[];references=[];tensors=[]
 with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
  prefix='campaigns/hybrid_mechanics_v1/AgF/';reported=json.loads(z.read(prefix+'result.json'));parent_payload=z.read(prefix+'relax/CONTCAR');parent=read(io.StringIO(parent_payload.decode()),format='vasp')
  for stage in ['relax','elastic','elastic_halfstep']:
   leaf=Path(tmp)/stage;leaf.mkdir();base=prefix+stage+'/'
   for name in ['vasprun.xml','INCAR','OUTCAR']:(leaf/name).write_bytes(z.read(base+name))
   xml=(leaf/'vasprun.xml').read_bytes();tree=ET.fromstring(xml);inc=Incar.from_file(leaf/'INCAR');steps=tree.findall('calculation');nelm=int(tree.find("parameters//i[@name='NELM']").text)
   signature=paw_signature(xml)
   if signature!=[dict(atomspertype=1,element='Ag',valence=11.,pseudopotential='PAW_PBE Ag 02Apr2005'),dict(atomspertype=1,element='F',valence=7.,pseudopotential='PAW_PBE F 08Apr2002')]:raise ValueError('Actual HSE PAW signature differs')
   def parameter(k):
    item=tree.find("parameters//i[@name='"+k+"']")
    if item is None:raise ValueError('Missing actual HSE parameter '+k)
    return item.text.strip()
   if parameter('LHFCALC').upper() not in ['T','TRUE','.TRUE.'] or abs(float(parameter('AEXX'))-.25)>1e-12 or abs(float(parameter('HFSCREEN'))-.2)>1e-12 or int(parameter('ISPIN'))!=1 or float(parameter('NELECT'))!=18 or float(parameter('ENMAX'))!=1050:raise ValueError('Actual scalar HSE06 contract differs')
   if any(parameter(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual extra Hamiltonian branch differs')
   if list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[6,6,6]:raise ValueError('Actual HSE mesh differs')
   iterations=[len(c.findall('scstep')) for c in steps]
   if not iterations or any(n<=0 or n>=nelm for n in iterations):raise ValueError('A source HSE electronic call did not close')
   if b'General timing and accounting' not in (leaf/'OUTCAR').read_bytes():raise ValueError('Source normal termination absent')
   q=charge_and_result(leaf)
   if q['charge_e']!=0 or q['NELECT']!=18:raise ValueError('Source quantum state differs')
   if stage=='relax':
    force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']).max()*.1)
    if force>.005 or stress>.05:raise ValueError('Actual HSE reference parent fails strict geometry gate')
   else:
    if z.read(base+'POSCAR')!=parent_payload or inc['IBRION']!=6 or inc['ISIF']!=3 or inc['NFREE']!=2 or float(inc['POTIM'])!=(.015 if stage=='elastic' else .0075):raise ValueError('Native input/undisplaced parent binding differs')
    tensor=read_native_tensor(leaf/'OUTCAR');tensors.append(tensor);frames=read(io.BytesIO(xml),format='vasp-xml',index=':');text=(leaf/'OUTCAR').read_text(errors='replace');lines=text.splitlines();tables=[i for i,line in enumerate(lines) if 'POSITION' in line and 'TOTAL-FORCE' in line]
    if len(tables)!=len(frames) or len(frames)!=len(steps):raise ValueError('Actual OUTCAR/XML force-call counts differ')
    (out/(stage+'_source_native.xml')).write_bytes(xml);(out/(stage+'_source_INCAR')).write_bytes(z.read(base+'INCAR'));(out/(stage+'_source_KPOINTS')).write_bytes(z.read(base+'KPOINTS'))
    for index in [13,14]:
     atoms=frames[index];step=steps[index];f=np.array([[float(v) for v in row.text.split()] for row in step.findall("varray[@name='forces']/v")]);stress=np.array([[float(v) for v in row.text.split()] for row in step.findall("varray[@name='stress']/v")])*.1;energy=float(step.find("energy/i[@name='e_0_energy']").text)
     if f.shape!=(2,3) or stress.shape!=(3,3) or not np.isfinite([*f.flat,*stress.flat,energy]).all() or np.linalg.norm(f,axis=1).max()<=.005:raise ValueError('Nontrivial actual reference required')
     table=np.array([[float(v) for v in lines[tables[index]+2+i].split()] for i in range(2)])
     if table.shape!=(2,6) or not np.allclose(table[:,3:],f,atol=6e-7,rtol=0):raise ValueError('OUTCAR/XML nonzero forces differ')
     _,distance=find_mic(table[:,:3]-atoms.positions,atoms.cell,pbc=True)
     if max(distance)>1e-5 or not np.allclose(atoms.cell.array,parent.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual native force/reference geometry mismatch')
     _,displacement=find_mic(atoms.positions-parent.positions,parent.cell,pbc=True)
     expected=.015 if stage=='elastic' else .0075
     if abs(max(displacement)-expected)>1e-6:raise ValueError('Selected force is not the actual prescribed atomic displacement')
     label=stage+'_frame'+str(index);write(out/(label+'_POSCAR'),atoms,format='vasp',direct=True,sort=False)
     references.append(dict(label=label,source_stage=stage,calculation_index_zero_based=index,XML_sha256=sha(xml),source_OUTCAR_sha256=sha(z.read(base+'OUTCAR')),POSCAR_file=label+'_POSCAR',POSCAR_sha256=sha((out/(label+'_POSCAR')).read_bytes()),energy_eV=energy,forces_eV_A=f.tolist(),stress_VASP_compressive_GPa=stress.tolist(),max_force_eV_A=float(np.linalg.norm(f,axis=1).max()),actual_atomic_displacement_A=float(max(displacement)),source_SCF_iterations=iterations[index],OUTCAR_XML_geometry_and_force_match=True))
   stages.append(dict(stage=stage,XML_sha256=sha(xml),actual_XML_PAW_signature=signature,normal_termination_verified=True,all_SCF_steps_verified=True,SCF_calls=len(steps),maximum_SCF_iterations=max(iterations),historical_CPU_reference_only_no_new_CPU_calculation=True))
  difference=float(np.linalg.norm(tensors[0]-tensors[1])/np.linalg.norm(tensors[1]))
  if abs(difference-reported['tensor_halfstep_difference'])>1e-12 or not np.allclose((tensors[1]+tensors[1].T)/2,reported['Cij_GPa'],atol=1e-10,rtol=0):raise ValueError('Actual reported HSE tensor/halfstep result differs')
 result=dict(source_archive_receipt=receipt,closed_stages=stages,source_native_tensors_GPa=[t.tolist() for t in tensors],tensor_halfstep_relative_difference=difference,halfstep_limit=.05,halfstep_QA_passed=difference<=.05,elastic_properties_admitted=False,nonzero_CPU_reference_frames=references,nontrivial_GPU_force_parity_verified=False,native_HSE_GPU_workflow_certified=False,new_CPU_scientific_calculations=0,analyzer_sha256=sha(Path(__file__).read_bytes()))
 (out/'analysis.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(output=str(out.relative_to(ROOT)),nonzero_references=len(references),actual_halfstep_difference=difference,elastic_admitted=False)))
if __name__=='__main__':main()
