"""Audit explicitly selected original LiOH strain attempts; never silently skip failures."""
from pathlib import Path
import argparse,hashlib,json
import audit_LiOH_soft_strain_v1 as original
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path,action='append',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise FileExistsError('Retain earlier audit')
 package,cfg,submission,parent=original.source_preflight();rows=[];proofs=[]
 for receipt in a.receipt:
  row,proof=original.audit_point(receipt,package,cfg,submission);rows.append(row);proofs.append(proof)
 if len({r['index'] for r in rows})!=len(rows):raise ValueError('Explicit duplicate point attempts require separate review')
 missing=sorted(set(range(5))-{r['index'] for r in rows});curves=None if missing else original.curvature_diagnostics(rows,cfg['engineering_strain_direction'],parent.get_volume())
 report=dict(case='LiOH_original_explicit_selected_attempts_v2',source_package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),selected_receipts=[str(p.relative_to(ROOT) if p.is_absolute() else p) for p in a.receipt],points_raw_verified=len(rows),missing_indices=missing,actual_raw_samples=rows,raw_evidence=proofs,curvature_diagnostics=curves,failed_attempts_silently_skipped=False,elastic_properties_admitted=False,stable_phase_proven=False,full_Hessian_verified=False,ionic_conductivity_S_cm=None,analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),raw_point_auditor_sha256=hashlib.sha256((ROOT/'scripts/audit_LiOH_soft_strain_v1.py').read_bytes()).hexdigest())
 a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps(dict(points_raw_verified=len(rows),missing_indices=missing,actual_raw_samples=rows)))
if __name__=='__main__':main()
