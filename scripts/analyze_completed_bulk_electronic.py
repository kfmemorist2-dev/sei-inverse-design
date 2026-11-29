"""Electronic evidence from hash-verified archived, completed PBE relaxations."""
from pathlib import Path
import hashlib
import json
import sys
import zipfile
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_AgF_hybrid_check import band_edges
from validate_interface_snapshot import electron_charge_from_xml

ROOT=Path(__file__).resolve().parents[1]

def main():
    bundles=ROOT/'results/server_bundles'
    manifest=json.loads((bundles/'manifest.json').read_text())
    seeds=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    phases={row['phase'] for row in seeds if row['role']=='SEI_phase_seed'}
    rows=[];missing=[]
    for record in manifest['archives']:
        phase=record['phase']
        if phase not in phases or record.get('kind'):continue
        source=bundles/record['file']
        if hashlib.sha256(source.read_bytes()).hexdigest()!=record['sha256']:
            raise ValueError('Archive hash mismatch')
        prefix=f'campaigns/bulk_pilot_v1/{phase}/'
        with zipfile.ZipFile(source) as archive:
            try:
                convergence=json.loads(archive.read(prefix+'convergence.json'))
                completed=json.loads(archive.read(prefix+'relax/completed.json'))
                payload=archive.read(prefix+'relax/vasprun.xml')
                if not convergence['accepted'] or not completed['electronic_converged']:
                    raise ValueError('Convergence gate not passed')
                if completed['max_force_eV_A']>.012 or max(abs(x) for r in completed['stress_GPa'] for x in r)>.1:
                    raise ValueError('Relaxed geometry gate not passed')
                if abs(electron_charge_from_xml(payload))>1e-6:raise ValueError('Nonneutral bulk')
                root=ET.fromstring(payload)
                nelm=int(root.find("parameters//i[@name='NELM']").text)
                if any(len(c.findall('scstep'))>=nelm for c in root.findall('calculation')):
                    raise ValueError('Unconverged electronic step')
                if int(root.find("parameters//i[@name='ISPIN']").text)!=1:
                    raise ValueError('Integer-filling helper is nonspin only')
                edges=band_edges(root)
                sigma=float(root.find("parameters//i[@name='SIGMA']").text)
                kmesh=[int(x) for x in archive.read(prefix+'relax/KPOINTS').decode().splitlines()[3].split()]
            except (KeyError,ValueError) as exc:
                missing.append(dict(phase=phase,reason=str(exc)));continue
        rows.append(dict(phase=phase,method='PBE_PAW54_scalar_relativistic_no_SOC',**edges,
            SIGMA_eV=sigma,kmesh=kmesh,ENCUT_stage=convergence['chosen'],
            source_archive=record['file'],archive_sha256=record['sha256'],
            XML_sha256=hashlib.sha256(payload).hexdigest(),
            band_screen='sampled_positive_gap' if edges['integer_filling_indirect_gap_eV']>0 else 'sampled_band_overlap',
            insulation_verified=False,electronic_conductivity_S_cm=None,
            scope='Sampled PBE bulk eigenvalues on numerically converged geometry; no defect/interface leakage'))
    output=dict(bulk_materials=rows,missing=missing,bundle_snapshot_utc=manifest['created_utc'],
        hybrid_results_are_separate=True,physical_electronic_conductivity_validated=False)
    (ROOT/'results/completed_bulk_electronic.json').write_text(json.dumps(output,indent=2))
    lines=['# 已完成体相的 PBE 电子结构筛查','',
        '| 相 | ENCUT 阶段 | k 网格 | 整数填充间接带隙 / eV |',
        '|---|---|---|---:|']
    for row in rows:
        lines.append(f"| {row['phase']} | {row['ENCUT_stage']} | {row['kmesh']} | {row['integer_filling_indirect_gap_eV']:.4f} |")
    lines.extend(['','仅使用通过体相数值收敛、力和应力门限的完整弛豫。原始 XML 来自哈希核查后的不可变归档；没有用未闭合轨迹代替体相最低点。',
        '', '正带隙或负能带重叠均是本采样网格、PBE、无 SOC 条件下的结果，不是电子电导率。AgF 的 HSE06 复核另存，避免根据 PBE 单一判断错误筛除或准入。'])
    (ROOT/'results/completed_bulk_electronic.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    for row in rows:print(row['phase'],round(row['integer_filling_indirect_gap_eV'],4),'eV sampled PBE')

if __name__=='__main__':main()
