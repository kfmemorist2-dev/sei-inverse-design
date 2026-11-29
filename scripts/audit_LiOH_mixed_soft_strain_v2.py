"""Explicit mixed-attempt LiOH five-point diagnostic; every source is raw reaudited."""
from pathlib import Path
import argparse,hashlib,json,zipfile
import xml.etree.ElementTree as ET
import audit_LiOH_soft_strain_v1 as original
import audit_LiOH_chunked_point0_v2 as recovery
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=argparse.ArgumentParser();p.add_argument('--original-receipt',type=Path,action='append',default=[]);p.add_argument('--recovery-receipt',type=Path);p.add_argument('--point4-recovery-receipt',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if not a.original_receipt and a.recovery_receipt is None and a.point4_recovery_receipt is None:raise ValueError('At least one explicit actual receipt required')
 if a.output.exists():raise FileExistsError('Retain earlier diagnostics')
 package,cfg,submission,parent=original.source_preflight();rows=[];sources=[]
 for receipt in a.original_receipt:
  row,proof=original.audit_point(receipt,package,cfg,submission)
  if row['index']==0:raise ValueError('Failed original point0 requires explicit recovery lineage')
  receipt_data=json.loads(receipt.read_bytes())
  with zipfile.ZipFile(ROOT/receipt_data['local_file']) as z:
   xml=z.read(receipt_data['source_work']+'/relax/vasprun.xml')
   if hashlib.sha256(xml).hexdigest()!=proof['XML_sha256']:raise ValueError('Actual free-energy source differs from audited XML')
   last=ET.fromstring(xml).findall('calculation')[-1];row['free_energy_eV']=float(last.find("energy/i[@name='e_fr_energy']").text)
  rows.append(row);sources.append(dict(kind='original_full_fixed_cell_relaxation',**proof))
 for index,receipt in [(0,a.recovery_receipt),(4,a.point4_recovery_receipt)]:
  if receipt is None:continue
  audited=recovery.audit(receipt,index)
  if not audited['raw_recovery_strain_point_accepted'] or audited['point']!=cfg['points'][index]:raise ValueError('Recovery belongs to another point or is not raw accepted')
  final=audited['final_reference'];point=audited['point'];rows.append(dict(index=index,free_energy_eV=final['free_energy_eV'],energy_eV=final['energy_eV'],amplitude=point['amplitude'],deformation_gradient=point['deformation_gradient'],Cauchy_tensile_GPa=final['Cauchy_tensile_GPa'],max_force_eV_A=final['max_force_eV_A']))
  sources.append(dict(kind='bounded_fixed_cell_recovery_with_independent_final_static',index=index,source_job=audited['source_job'],source_archive_receipt=audited['source_archive_receipt'],final_XML_sha256=final['XML_sha256'],source_raw_reaudit=audited))
 if len({r['index'] for r in rows})!=len(rows):raise ValueError('Duplicate point attempts cannot be merged')
 missing=sorted(set(range(5))-{r['index'] for r in rows});E0_curves=None if missing else original.curvature_diagnostics(rows,cfg['engineering_strain_direction'],parent.get_volume())
 curves=None if missing else original.curvature_diagnostics([dict(row,energy_eV=row['free_energy_eV']) for row in rows],cfg['engineering_strain_direction'],parent.get_volume())
 result=dict(case='LiOH_explicit_mixed_source_soft_strain_v2',source_package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),actual_raw_samples=rows,actual_source_evidence=sources,points_raw_verified=len(rows),missing_indices=missing,curvature_diagnostics=curves,energy_curvature_semantics="actual e_fr_energy conjugate to reported forces/stresses",E0_curvature_diagnostics=E0_curves,failed_source_energy_or_force_reused=False,strained_zero_stress_gate_applied=False,common_neutral_parent_and_prescribed_strain_family_verified=True,internal_basin_or_full_phase_stability_proven=False,elastic_properties_admitted=False,full_Hessian_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),raw_auditor_sha256={name:hashlib.sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in ['audit_LiOH_soft_strain_v1.py','audit_LiOH_chunked_point0_v2.py']})
 a.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps(dict(points_raw_verified=len(rows),missing_indices=missing,curvature_diagnostics=curves)))
if __name__=='__main__':main()
