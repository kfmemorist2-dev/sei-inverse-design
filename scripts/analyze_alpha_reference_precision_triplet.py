"""Re-audit three raw baseline calls and corroborate one direction; no full-precision admission."""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys
from softmode_curvature_contract import centered_curvature
ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--setting',choices=['reference','cutoff','kfine','joint'],default='reference');args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False);rows=[];proof=[]
    for label in [args.setting+'_'+point for point in ['center','minus','plus']]:
        out=args.output/label
        subprocess.run([sys.executable,str(ROOT/'scripts/audit_alpha_reference_center_checkpoint.py'),
            '--endpoint',label,'--checkpoint-manifest',str(args.manifest),'--output',str(out)],check=True,stdout=subprocess.PIPE,text=True)
        raw=(out/'analysis.json').read_bytes();point=json.loads(raw)
        rows.append(dict(amplitude_A=point['amplitude_A'],energy_eV=point['energy_eV'],projected_force_eV_A=point['projected_force_eV_A']))
        proof.append(dict(endpoint=label,point_audit_sha256=hashlib.sha256(raw).hexdigest(),XML_sha256=point['XML_sha256'],checkpoint_sha256=point['checkpoint_sha256']))
    if len({v['checkpoint_sha256'] for v in proof})!=1:raise ValueError('One transferred raw snapshot required')
    config=json.loads((ROOT/'deployment/alpha_Li3N_softmode_precision_v1/manifest.json').read_text())
    curve=centered_curvature(rows,.03,config['metadata']['energy_odd_component_limit_eV'])
    report=dict(setting=args.setting,setting_curvature=curve,rows=rows,raw_evidence=proof,actual_selected_triplet_raw_reaudited=True,
        source_manifest=str(args.manifest),precision_settings_completed=1,required_precision_settings=4,precision_curvature_accepted=None,
        relaxed_phase_admitted=False,full_phonon_stability_verified=False,
        limitation='Only the selected three-point setting is admitted here; all four settings and relaxed-phase checks remain required.')
    if args.setting=='reference':report.update(reference_setting_curvature=curve,actual_reference_triplet_raw_reaudited=True)
    (args.output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (args.output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(curve))


if __name__=='__main__':main()
