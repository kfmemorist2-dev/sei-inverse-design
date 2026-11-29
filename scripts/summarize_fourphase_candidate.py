from pathlib import Path
import hashlib
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[1]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    base=ROOT/'results/dedicated_hosts/fourphase_v2'
    source=base/'queue/fourphase_zeroP_v2_20261105/result.json'
    candidate=json.loads(source.read_text());rows=[]
    for r in candidate['results']:
        path=ROOT/'results/server_snapshots'/r['phase']/'elastic_QA.json'
        truth=json.loads(path.read_text()) if path.exists() else None
        row=dict(phase=r['phase'],model_E_GPa=r.get('properties',{}).get('E_GPa'),
            model_numerical_checks_passed=r.get('accepted_model_elasticity',False),
            relation=r['training_relation'],DFT_verified=False,relative_E_error=None,
            relative_tensor_error=None,relative_B_over_G_error=None,model_sha256=r['model_sha256'])
        if truth and truth.get('accepted'):
            tc=np.array(truth['Cij_GPa']);mc=np.array(r['C_raw_GPa']);mc=(mc+mc.T)/2
            row.update(DFT_verified=True,DFT_properties=truth['properties'],DFT_QA_sha256=sha(path),
                relative_E_error=abs(r['properties']['E_GPa']/truth['properties']['E_GPa']-1),
                relative_tensor_error=float(np.linalg.norm(mc-tc)/np.linalg.norm(tc)),
                relative_B_over_G_error=abs(r['properties']['B_over_G']/truth['properties']['B_over_G']-1))
        rows.append(row)
    interface=[]
    for file in [ROOT/'results/dedicated_hosts/interface_validation_v2_20261105/result.json',
                 base/'queue/fourphase_interface_validation_v2_20261105/result.json']:
        data=json.loads(file.read_text())
        for model in {r['model'] for r in data['rows']}:
            values=[r for r in data['rows'] if r['model']==model]
            interface.append(dict(model=model,frames=len(values),independent_structure_families=1,
                force_component_MAE_eV_A=float(np.mean([r['force_component_MAE_eV_A'] for r in values])),
                mobile_force_component_MAE_eV_A=float(np.mean([r['mobile_force_component_MAE_eV_A'] for r in values])),
                stress_component_MAE_GPa=float(np.mean([r['stress_component_MAE_GPa'] for r in values])),
                source=str(file.relative_to(ROOT)),source_sha256=sha(file)))
    result=dict(materials=rows,interface_validation=interface,source=str(source.relative_to(ROOT)),source_sha256=sha(source),
        training_neutral_bulk_frames=165,training_phases=['LiF','Li2S','Li2O','Li3N'],
        heldout_from_this_finetune=['all_Ag_phases','all_interfaces','all_multiphase','Li2CO3','Li3PO4'],
        foundation_pretraining_overlap_known=False,production_MD_admitted=False,
        next_calculation='Model-only static periodic binary elastic pilots, requiring independent DFT query checks before material ranking',
        ionic_conductivity_labels_created=0)
    (ROOT/'results/fourphase_model_validation.json').write_text(json.dumps(result,indent=2))
    lines=['# 四相 GPU 微调候选的数值验证','',
        '使用165帧中性独立DFT体相标签微调100轮；LiF/Li2S/Li2O/alpha-Li3N属于训练家族，所有Ag相与界面均未参与本次微调。基础模型预训练重叠未知。','',
        '| 相 | 本次微调关系 | 模型零压 E / GPa | DFT E 误差 | DFT 张量误差 | DFT B/G 误差 |',
        '|---|---|---:|---:|---:|---:|']
    for r in rows:
        text=lambda k: f"{r[k]:.2%}" if r.get(k) is not None else '缺合格DFT参考'
        relation='训练家族' if r['relation']=='fine_tune_training_family' else '本次微调留出'
        lines.append(f"| {r['phase']} | {relation} | {r['model_E_GPa']:.3f} | {text('relative_E_error')} | {text('relative_tensor_error')} | {text('relative_B_over_G_error')} |")
    lines+=['','| 模型 | 界面帧数 | 全原子力 MAE / eV Å⁻¹ | 移动原子力 MAE / eV Å⁻¹ | 应力 MAE / GPa |',
        '|---|---:|---:|---:|---:|']
    for r in interface:lines.append(f"| {r['model']} | {r['frames']} | {r['force_component_MAE_eV_A']:.5f} | {r['mobile_force_component_MAE_eV_A']:.5f} | {r['stress_component_MAE_GPa']:.5f} |")
    lines+=['','27帧来自同一条约束界面弛豫轨迹，是一个相关结构家族。固定原子反力保留，另列移动原子误差；未当成27个独立测试体系。',
        '','AgF模型内部弹性正定不能覆盖其独立PBE负C44结果；Li2CO3/Li3PO4的独立DFT QA仍未齐。静态模型试算与生产MD准入分开，尚无可据此宣称的最佳配比、断裂韧性或电导率。']
    (ROOT/'results/fourphase_model_validation.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Updated fourphase candidate validation, preserving training/heldout and model/DFT distinctions')

if __name__=='__main__':main()
