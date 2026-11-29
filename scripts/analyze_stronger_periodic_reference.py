"""Compare a stronger DFT reference using saved actual-GPU predictions of identical atoms."""
from pathlib import Path
import hashlib
import json
import tempfile
import zipfile
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/periodic_DFT_elastic_v1_reference'
    row=next(r for r in json.loads((source/'partial_result.json').read_text())['results'] if r['name']=='reference1250')
    old=ROOT/'results/periodic_DFT_validation_V100_v1/LiF_050pct_registry0_raw.zip'
    with zipfile.ZipFile(source/'reference1250_raw.zip') as z,zipfile.ZipFile(old) as previous,tempfile.TemporaryDirectory() as tmp:
        if z.read('POSCAR')!=previous.read('POSCAR'):raise ValueError('Not identical frozen geometry and atom order')
        xml=z.read('vasprun.xml')
        if hashlib.sha256(xml).hexdigest()!=row['XML_sha256']:raise ValueError('Strong-reference XML differs')
        if hashlib.sha256(z.read('OUTCAR')).hexdigest()!=row['OUTCAR_sha256']:raise ValueError('Strong-reference OUTCAR differs')
        folder=Path(tmp);(folder/'vasprun.xml').write_bytes(xml);new=charge_and_result(folder)
        (folder/'vasprun.xml').write_bytes(previous.read('vasprun.xml'));base=charge_and_result(folder)
    if new['charge_e']!=0 or new['NELECT']!=232:raise ValueError('Neutral periodic reference contract differs')
    if abs(new['energy_eV']-row['energy_eV'])>1e-7 or not np.allclose(new['forces_eV_A'],row['forces_eV_A'],atol=1e-7,rtol=0):
        raise ValueError('Reference result differs from actual quantum output')
    predictions=ROOT/'results/periodic_DFT_model_validation_v2/result.json'
    rows=[]
    for prediction in json.loads(predictions.read_text())['rows']:
        if prediction['case']!='LiF_050pct_registry0':continue
        forces=np.array(prediction['forces_model_eV_A']);stress=np.array(prediction['stress_model_ASE_eV_A3'])*160.21766208
        rows.append(dict(model=prediction['model'],model_sha256=prediction['model_sha256'],
            energy_error_meV_atom=(prediction['predicted_energy_eV']-new['energy_eV'])/50*1000,
            force_component_MAE_eV_A=float(abs(forces-new['forces_eV_A']).mean()),
            maximum_force_component_error_eV_A=float(abs(forces-new['forces_eV_A']).max()),
            stress_component_MAE_GPa=float(abs(stress+new['stress_VASP_kbar']*.1).mean())))
    if len(rows)!=3:raise ValueError('Expected three saved GPU predictions')
    comparison=dict(energy_shift_meV_atom=(new['energy_eV']-base['energy_eV'])/50*1000,
        max_force_component_shift_eV_A=float(abs(new['forces_eV_A']-base['forces_eV_A']).max()),
        max_stress_component_shift_GPa=float(abs(new['stress_VASP_kbar']-base['stress_VASP_kbar']).max()*.1),
        strong_DFT_fmax_eV_A=float(np.linalg.norm(new['forces_eV_A'],axis=1).max()))
    report=dict(reference_comparison=comparison,models=rows,strong_setting=row['setting'],
        raw_archive_sha256=hashlib.sha256((source/'reference1250_raw.zip').read_bytes()).hexdigest(),
        source_GPU_predictions_sha256=hashlib.sha256(predictions.read_bytes()).hexdigest(),
        model_inference_repeated=False,independent_geometries_added=0,independent_DFT_elastic_tensor=False,
        isolated_cutoff_and_k_convergence_verified=False,training_admitted=False,production_MD_admitted=False)
    (source/'analysis.json').write_text(json.dumps(report,indent=2))
    lines=['# 同一周期构型的更强DFT参考','',
        '50原子LiF/Li₂S冻结构型的POSCAR字节和原子序完全相同；重新核新XML/OUTCAR及中性NELECT232，所有电子步收敛。新参考为1250eV/k8×6×2，旧参考1050eV/k6×4×1。复用已保存的三个真实GPU模型预测，不把相同几何的新参考算作新增独立结构。','',
        f"新旧参考能量变化{comparison['energy_shift_meV_atom']:.6f} meV/atom，最大力分量变化{comparison['max_force_component_shift_eV_A']:.6f} eV/Å，最大应力分量变化{comparison['max_stress_component_shift_GPa']:.6f} GPa。新参考仍有DFT残余力{comparison['strong_DFT_fmax_eV_A']:.6f} eV/Å。",'',
        '| 模型 | 能量误差 meV/atom | 力MAE eV/Å | 应力MAE GPa |','|---|---:|---:|---:|']
    for r in rows:lines.append(f"| {r['model']} | {r['energy_error_meV_atom']:.5f} | {r['force_component_MAE_eV_A']:.6f} | {r['stress_component_MAE_GPa']:.6f} |")
    lines+=['','这里同时改变了cut/k，不能代替分别收敛检查。1450eV同k与1250eV更密k对照继续；尚未得到DFT极小值或Cij。相同构型的参考更新也不解决温度、应变、拓扑泛化问题。']
    (source/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8');print(json.dumps(report))


if __name__=='__main__':main()
