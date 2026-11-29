from pathlib import Path
import json
import hashlib
import sqlite3
from contextlib import closing
from transport_population_metadata import build_population_models

ROOT=Path(__file__).resolve().parents[1]

def silver_reference():
    from crystal_Ag_reference_ingest import CALCULATION, PHASE_ID
    path=ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite'
    if not path.is_file():
        return None
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        rows=db.execute("""SELECT r.source_audit_path,r.source_audit_sha256,o.quantity,o.value_json
                           FROM calculation_record r JOIN property_observation o ON o.calculation_id=r.id
                           WHERE r.id=? AND r.single_phase_id=? AND o.quantity IN ('E_GPa','B_over_G')""",
                        (CALCULATION,PHASE_ID)).fetchall()
    if not rows:
        return None
    source,digest=rows[0][:2]
    if len(rows)!=2 or any(r[:2]!=(source,digest) for r in rows) or hashlib.sha256((ROOT/source).read_bytes()).hexdigest()!=digest:
        raise ValueError('Ag reference record and raw audit do not agree')
    return dict(calculation_id=CALCULATION,source_audit=source,source_audit_sha256=digest,
                reference_only=True,**{name:json.loads(value) for _,_,name,value in rows})


def carbonate_precision_evidence(baseline_path):
    source = ROOT / "results/carbonate_cut_precision_raw_20261120/precision_comparison.json"
    if not source.is_file():
        return None
    payload = source.read_bytes()
    baseline_hash = hashlib.sha256(baseline_path.read_bytes()).hexdigest()
    controls = {}
    for row in json.loads(payload)["controls"]:
        variant = row["variant"]
        points = row["closed_indices"]
        missing = row["missing_indices"]
        if (variant in controls or row["baseline_audit_sha256"] != baseline_hash
                or sorted(points + missing) != list(range(24))
                or sorted(p["index"] for p in row["raw_points"]) != points):
            raise ValueError(f"Unexpected carbonate elastic precision provenance or coverage: {variant}")
        result = row["full_tensor_comparison"]
        if bool(result) != (not missing):
            raise ValueError(f"Full tensor comparison and audited coverage disagree: {variant}")
        controls[variant] = dict(ENCUT_eV=row["ENCUT_eV"], kmesh=row["kmesh"],
                                 audited_indices=points, missing_indices=missing,
                                 variant_tensor_passed=(result["control_fit"]["accepted"] if result else None),
                                 modulus_deltas_GPa=(result["modulus_deltas_GPa"] if result else None),
                                 tensor_differences=(result["differences"] if result else None))
    if set(controls) != {"cut1150", "kfine"}:
        raise ValueError("Expected both independent carbonate elastic precision controls")
    return dict(source_audit=source.relative_to(ROOT).as_posix(),
                source_audit_sha256=hashlib.sha256(payload).hexdigest(),
                baseline_audit_sha256=baseline_hash, controls=controls)


def silver_fluoride_shear_evidence():
    source = ROOT / "results/AgF_HSE_shear_observable_replay_v1.json"
    if not source.is_file():
        return None
    payload = source.read_bytes()
    replay = json.loads(payload)
    hse = ROOT / "results/AgF_HSE_closed_raw_audit_v1/analysis.json"
    pbe = ROOT / "results/AgF_PBE_shear_raw_20261115/energy_stress_crosscheck.json"
    for path, key in ((hse, "source_HSE_audit_sha256"), (pbe, "source_PBE_audit_sha256")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != replay[key]:
            raise ValueError(f"AgF shear audit provenance changed: {path}")
    receipt = replay["source_HSE_archive"]
    archive = ROOT / receipt["local_file"]
    if archive.stat().st_size != receipt["bytes"] or hashlib.sha256(archive.read_bytes()).hexdigest() != receipt["sha256"]:
        raise ValueError("AgF HSE raw archive provenance changed")
    slopes = [point["PK2_central_shear_slope_GPa"]
              for stage in replay["HSE_stage_shears"] for point in stage["shears"]]
    submission = ROOT / "results/AgF_PBE_on_HSE_parent_shear_submission.json"
    job = json.loads(submission.read_bytes())
    manifest = ROOT / job["package"] / "manifest.json"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != job["manifest_sha256"]:
        raise ValueError("AgF fixed-parent comparison campaign identity changed")
    fixed_path = ROOT / "results/AgF_PBE_on_HSE_parent_shear_GPU_v1/analysis.json"
    fixed_parent = None
    if fixed_path.is_file():
        data = fixed_path.read_bytes()
        result = json.loads(data)
        raw_points = result["raw_points"]
        audited_jobs = sorted(int(point["source_job"]) for point in raw_points)
        accounted_jobs = sorted(item["job_id"] for item in result["scheduled_array"]["parsed_children"].values()
                                if item["state"] == "COMPLETED" and item["exit_code"] == "0:0")
        if (hashlib.sha256(submission.read_bytes()).hexdigest() != result["source_submission_sha256"]
                or result["source_manifest_sha256"] != job["manifest_sha256"]
                or len(raw_points) != 3 or audited_jobs != accounted_jobs
                or result["stiffness_admitted"] or result["HSE_XC_effect_separately_validated"]):
            raise ValueError("AgF fixed-parent raw evidence does not match its campaign or scope")
        fixed_parent = dict(
            source_audit=fixed_path.relative_to(ROOT).as_posix(),
            source_audit_sha256=hashlib.sha256(data).hexdigest(),
            PBE_parent=result["baseline_PBE_parent"],
            PBE_on_HSE_parent=result["PBE_on_HSE_parent"],
        )
    return dict(source_audit=source.relative_to(ROOT).as_posix(),
                source_audit_sha256=hashlib.sha256(payload).hexdigest(),
                original_PBE_probes_negative=replay["all_tested_PBE_shear_probes_negative"],
                HSE_PK2_shear_slope_range_GPa=[min(slopes), max(slopes)],
                HSE_tensor_halfstep_relative_difference=replay["HSE_native_tensor_halfstep_relative_difference"],
                HSE_tensor_passed=replay["HSE_native_tensor_halfstep_gate_passed"],
                HSE_elastic_properties_admitted=replay["full_HSE_elasticity_admitted"],
                cross_functional_same_parent_in_replay=replay["same_parent_geometry_and_settings_across_XC"],
                fixed_parent_PBE_submission=job,
                fixed_parent_PBE_raw_audit=fixed_parent)


def main():
    seeds=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    electronic={r['phase']:r for r in json.loads((ROOT/'results/completed_bulk_electronic.json').read_text())['bulk_materials']}
    elastic={r['phase']:r for r in json.loads((ROOT/'results/numerically_verified_elastic.json').read_text())['materials']}
    directional_path=ROOT/'results/bulk_directional_elastic_v2/analysis.json'
    directional={r['phase']:r for r in json.loads(directional_path.read_text())['materials']} if directional_path.exists() else {}
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    population_models=build_population_models()
    symmetry_file=registry.get('actual_defect_path_symmetry_audit')
    symmetry_report=json.loads((ROOT/symmetry_file).read_text()) if symmetry_file else None
    symmetry_by_phase={row['phase']:row for row in symmetry_report['phases']} if symmetry_report else {}
    graph_file=registry.get('LiF_actual_periodic_graph_audit')
    actual_LiF_graph=json.loads((ROOT/graph_file).read_text()) if graph_file else None
    integer_graph_file=registry.get('geometric_hop_network_integer_reaudit')
    integer_graphs={}
    if integer_graph_file:
        payload=(ROOT/integer_graph_file).read_bytes()
        integer_graphs={row['phase']:dict(source_audit=integer_graph_file,source_audit_sha256=hashlib.sha256(payload).hexdigest(),
            source_original_cell_sha256=row['source_raw_CONTCAR_sha256'],
            exact_first_single_connected_3D_radius_A=row['exact_first_single_connected_3D_radius_A'],
            original_cell_only_not_automatic_admission_for_stricter_parent_or_charged_path=True,
            kinetic_network_verified=False,ionic_conductivity_S_cm=None) for row in json.loads(payload)['phases']}
    direct_initial_file=registry.get('Li3N_direct_vertical_initial_audit')
    direct_initial=json.loads((ROOT/direct_initial_file).read_text()) if direct_initial_file else None
    direct_final_file=registry.get('Li3N_direct_vertical_final_audit')
    direct_final=json.loads((ROOT/direct_final_file).read_text()) if direct_final_file else None
    direct_path_file=registry.get('Li3N_direct_vertical_NEB_raw_audit')
    direct_path=json.loads((ROOT/direct_path_file).read_text()) if direct_path_file else None
    direct_winding_file=registry.get('Li3N_direct_vertical_NEB_winding_audit')
    direct_winding=json.loads((ROOT/direct_winding_file).read_text()) if direct_winding_file else None
    direct_controls_file=registry.get('Li3N_direct_vertical_frozen_raw_audit')
    direct_controls=json.loads((ROOT/direct_controls_file).read_text()) if direct_controls_file else None
    oxide_file=registry.get('Li2O_charged_NEB_raw_audit')
    oxide=json.loads((ROOT/oxide_file).read_text()) if oxide_file else None
    other_controls={}
    for phase,key in [('LiF','LiF_frozen_cut_k_raw_audit'),('Li2O','Li2O_frozen_cut_k_raw_audit')]:
        file=registry.get(key)
        if file:
            control=json.loads((ROOT/file).read_text())
            if control.get('all_expected_calls_closed') and control.get('frozen_geometry_energy_sensitivity_accepted'):
                other_controls[phase]=control
    records=[]
    pilot_path=ROOT/'results/GPU_neb_194786/neb_result.json'
    pilot=json.loads(pilot_path.read_text()) if pilot_path.exists() else None
    nitride_path=ROOT/'results/Li3N_basal_NEB_P40_v1/audit.json'
    nitride=json.loads(nitride_path.read_text()) if nitride_path.exists() else None
    refined_nitride_path=ROOT/'results/Li3N_refined_endpoint_chain_v1/analysis.json'
    refined_nitride=json.loads(refined_nitride_path.read_text()) if refined_nitride_path.exists() else None
    refined_control_file=registry.get('Li3N_refined_frozen_cut_k_raw_audit')
    refined_controls=json.loads((ROOT/refined_control_file).read_text()) if refined_control_file else None
    refined_controls_passed=bool(refined_controls and refined_controls.get('case')=='Li3N_refined_chain_frozen_checks_v2'
        and refined_controls.get('all_expected_calls_closed') and refined_controls.get('frozen_geometry_energy_sensitivity_accepted')
        and refined_controls.get('phase_specific_target_eV')==.0005 and refined_controls.get('reference_mode')=='fresh_same_geometry_reference')
    fluoride_path=ROOT/'results/LiF_NEB_GPU_194815/audit.json'
    fluoride=json.loads(fluoride_path.read_text()) if fluoride_path.exists() else None
    contact_path=next((ROOT/f'results/Li_contact_witnesses_{v}/latest.json' for v in ['v4','v3','v2']
        if (ROOT/f'results/Li_contact_witnesses_{v}/latest.json').exists()),None)
    contact=json.loads(contact_path.read_text()) if contact_path else {}
    frozen_path=ROOT/'results/Li2S_frozen_path_convergence_v1/analysis.json'
    frozen=json.loads(frozen_path.read_text()) if frozen_path.exists() else {}
    transport={'Li2S':('体相空位NEB试算已收敛；冻结构型k点/截断能检查通过，80原子尺寸检查中'
        if frozen.get('frozen_geometry_numerical_sensitivity_accepted') else '体相空位NEB试算已收敛；尺寸/k点/截断能验证中') if pilot and pilot.get('force_converged') else '等待有效NEB结果',
        'LiF':('53原子体相空位试算0.65737eV；六次冻结初态/鞍点cut/k检查通过10meV门槛，尺寸/完整网络仍待验证' if 'LiF' in other_controls else '53原子体相空位试算0.65737eV已过原力门槛；六次冻结cut/k检查已迁P40实际GPU执行') if fluoride else '端点审计通过，53原子GPU CI-NEB已启动',
        'Li3N':('基面真实DFT快照链约9.235meV、含精端点过0.005力门槛；固定初态/鞍点cut/k检查通过0.5meV门槛，α相Γ虚频未解决，跨轨道/跨层及尺寸检查未完成' if refined_controls_passed else '基面真实DFT快照链约9.235meV、含精端点过0.005力门槛；精路径cut/k检查排队、跨轨道NEB运行') if refined_nitride else '基面试算约0.01058eV；更严力和数值检查中',
        'Li2O':('23原子指定空位路径0.29198eV；六次冻结初态/鞍点cut/k检查通过10meV门槛，尺寸/完整网络仍待验证' if 'Li2O' in other_controls else '23原子指定空位路径0.29198eV已过原力门槛；六次冻结cut/k控制入V100 GPU0队列') if oxide else '23原子P40 CI-NEB已结束，完整原始输出待独立验收',
        'Li2CO3':(f"前两类95原子路径已成对审计，GPU NEB作业{registry['carbonate_class0_NEB_GPU_job']}/{registry['carbonate_class1_NEB_GPU_job']}已提交；第二类初态复用完全相同的已审计输出，尚无验收势垒" if registry.get('carbonate_class1_NEB_GPU_job') else (f"三类路径端点已计算/在途；首类95原子端点成对验收，GPU NEB作业{registry['carbonate_class0_NEB_GPU_job']}已提交，尚无验收势垒" if registry.get('carbonate_class0_NEB_GPU_job') else '三类几何路径的真实端点已在主Slurm GPU数组运行/排队；并行上限3')),
        'Li3PO4':'五类几何路径的真实端点已入主Slurm GPU数组；并行上限3，127原子容量仍需实际检查',
        'AgF':'无本征Li空位；待含Li界面/明确Li占位的输运模型',
        'Ag2S':'无本征Li空位；待含Li界面/明确Li占位的输运模型'}
    if registry.get('carbonate_class2_NEB_GPU_job'):
        transport['Li2CO3']=f"三类95原子路径均已成对审计，GPU NEB作业{registry['carbonate_class0_NEB_GPU_job']}/{registry['carbonate_class1_NEB_GPU_job']}/{registry['carbonate_class2_NEB_GPU_job']}已提交；完全相同的初态按实际输入复用，尚无验收势垒"
    carbonate_file=registry.get('carbonate_class2_NEB_actual_raw_audit')
    carbonate=json.loads((ROOT/carbonate_file).read_bytes()) if carbonate_file else None
    if carbonate and carbonate['full_path_raw_accepted']:
        transport['Li2CO3']=f"第3类95原子空位路径已原始验收，正/反向势垒{carbonate['forward_barrier_eV']:.6f}/{carbonate['reverse_barrier_eV']:.6f}eV；其余两类及三维输运仍待验证"
        control_file=registry.get('carbonate_class2_frozen_checks_actual_raw_audit')
        if control_file:
            control=json.loads((ROOT/control_file).read_bytes())
            if (control['all_expected_calls_closed'] and control['frozen_geometry_energy_sensitivity_accepted']
                and control['source_trajectory_sha256']==carbonate['climb_trajectory_sha256']):
                transport['Li2CO3']+='；同一初态与鞍点的六次截断能和 k 点复验通过 1 meV 门槛'
    tight_fluoride_file=registry.get('LiF_tight_seeded_NEB_complete_raw_audit')
    tight_fluoride=json.loads((ROOT/tight_fluoride_file).read_bytes()) if tight_fluoride_file else None
    if tight_fluoride and tight_fluoride['full_tight_path_raw_accepted']:
        transport['LiF']=f"53原子严格路径已原始验收，势垒{tight_fluoride['forward_barrier_eV']:.6f}eV；同构型cut/k验证与尺寸、完整网络分开记录"
    oxide_size_file = 'results/Li2O_80atom_endpoint_audit_20261120/NEB_independent_audit.json'
    oxide_size_path = ROOT / oxide_size_file
    oxide_size = (json.loads(oxide_size_path.read_bytes()).get('terminal') or {}) if oxide_size_path.exists() else {}
    oxide_matched_path = 'results/Li2O_matched_size_raw_20261124/Li2O_matched_size_raw_audit_20261124.json'
    oxide_matched = json.loads((ROOT / oxide_matched_path).read_bytes()) if (ROOT / oxide_matched_path).exists() else {}
    oxide_size_gap = oxide_matched.get('matched_size_small_minus_large_frozen_energy_difference_eV')
    if oxide_size.get('complete_path_raw_audited'):
        transport['Li2O'] += (
            f"；80原子指定空位路径已从原始输出验收，正/反向势垒"
            f"{oxide_size['forward_barrier_eV']:.6f}/{oxide_size['reverse_barrier_eV']:.6f}eV"
        )
    if oxide_size_gap is not None:
        transport['Li2O'] += f"；匹配 k 点密度后，小/大超胞冻结初态与鞍点的能差仍相差 {oxide_size_gap:.5f} eV"
    sulfide_size_file=registry.get('Li2S_size_NEB_complete_raw_audit')
    sulfide_size=json.loads((ROOT/sulfide_size_file).read_bytes()) if sulfide_size_file else None
    if sulfide_size and sulfide_size['full_pilot_force_gate_accepted']:
        transport['Li2S']=f"80原子路径已原始验收，正/反向势垒{sulfide_size['forward_barrier_eV']:.6f}/{sulfide_size['reverse_barrier_eV']:.6f}eV；超胞尺寸收敛待验证"
    sulfide_rotation_file = registry.get('Li2S_rotation_complete_raw_audit')
    sulfide_rotation_passed = False
    if sulfide_rotation_file:
        rotation = json.loads((ROOT / sulfide_rotation_file).read_bytes())
        parity = rotation['audited_cases'].get('symmetry_probe', {}).get('diagnostics', {})
        if not rotation['pending_cases'] and len(parity) == 4 and all(
            row['actual_energy_force_parity_accepted'] for row in parity.values()
        ):
            sulfide_rotation_passed = True
            transport['Li2S'] += '；80原子冻结初态和鞍点的四组轴向旋转对照通过能量与力门槛'
    sulfide_grid_file = registry.get('Li2S_matched_grid_size_complete_raw_audit')
    if sulfide_grid_file:
        matched = json.loads((ROOT / sulfide_grid_file).read_bytes())
        gap = matched['matched_size_small_minus_large_frozen_energy_difference_eV']
        if not matched['pending_cases'] and gap is not None:
            transport['Li2S'] += f'；匹配等效原胞 k 网格后，23与80原子冻结能差仍相差{abs(gap):.5f}eV'
    if registry.get('phosphate_class0_NEB_GPU_job'):
        transport['Li3PO4']=f"原SG31磷酸盐首类127原子端点成对验收，GPU CI-NEB作业{registry['phosphate_class0_NEB_GPU_job']}已提交，申请单GPU及110GiB内存；其余类端点继续核查。不是gamma/Pnma晶型，尚无验收势垒"
    phosphate_retry=registry.get('phosphate_class0_NEB_cold_start_submission')
    if phosphate_retry:
        retry=json.loads((ROOT/phosphate_retry).read_bytes())
        transport['Li3PO4']=f"原SG31晶型首类127原子端点已成对验收。原GPU作业{retry['previous_failed_job']}因暂存空间预检退出；GPU补算{retry['job']}已排队，沿用原端点与DFT设置，关闭波函数文件写入。原SG31与γ/Pnma分别追踪，当前尚无验收势垒"
    if registry.get('Li3N_cross_refined_initial_finite_negative_direction_observed'):
        transport['Li3N']+='；跨轨道原初态在实际带电模型中观察到负方向，正负分支弛豫寻找稳定缺陷，旧零向前能差不作稳态迁移势垒'
    terminal_paths={}
    for phase,keys in {
        'Li2CO3':[f'carbonate_class{i}_NEB_actual_raw_audit' for i in range(3)],
        'Li3PO4':['phosphate_class0_NEB_actual_raw_audit'],
    }.items():
        accepted=[]
        for key in keys:
            filename=registry.get(key)
            if filename:
                report=json.loads((ROOT/filename).read_bytes())
                if report['full_path_raw_accepted']:
                    accepted.append(dict(source_audit=filename,**report))
        terminal_paths[phase]=accepted
        if phase=='Li2CO3' and len(accepted)==3:
            values=' / '.join(f"{a['forward_barrier_eV']:.6f}" for a in accepted)
            controls_complete=all(registry.get(f'carbonate_class{i}_frozen_checks_actual_raw_audit') for i in range(3))
            control_text='三类固定几何cut/k精度对照均已原始验收' if controls_complete else '部分固定几何精度对照待验收'
            transport[phase]=f"三类95原子指定路径已原始验收，正向势垒依次为 {values} eV。{control_text}。尺寸、端点稳定性和完整输运网络待验证"
        if phase=='Li3PO4' and accepted:
            precision='固定几何cut/k精度对照已原始验收' if registry.get('phosphate_class0_frozen_checks_actual_raw_audit') else '精度对照待验收'
            transport[phase]=f"SG31晶型127原子首类路径已原始验收，正反势垒均为 {accepted[0]['forward_barrier_eV']:.6f} eV。{precision}，尺寸和端点稳定性待验证。γ相单独推进端点弛豫"
    carbonate_elastic_path=ROOT/registry.get('carbonate_complete24_strict_actual_raw_audit','results/carbonate_all24_actual_raw_audit_v1.json')
    carbonate_elastic=json.loads(carbonate_elastic_path.read_bytes()) if carbonate_elastic_path.exists() else None
    carbonate_precision = carbonate_precision_evidence(carbonate_elastic_path) if carbonate_elastic else None
    agf_shear = silver_fluoride_shear_evidence()
    for seed in seeds:
        if seed['role']!='SEI_phase_seed':continue
        phase=seed['phase'];properties=elastic.get(phase)
        original_properties=properties
        strict_file=registry.get('strict_bulk_GPU_native_audits',{}).get(phase)
        strict=json.loads((ROOT/strict_file).read_text()) if strict_file else None
        if strict:
            if not strict['raw_native_tensor_audit_passed'] or not strict['strict_parent_geometry_passed']:raise ValueError('Strict elastic input is not actually audited')
            properties=dict(strict['properties'],phase=phase,role=seed['role'],
                parent_zero_stress_geometry_gate_passed=True,parent_max_force_eV_A=strict['parent_force_eV_A'],
                parent_max_stress_component_GPa=strict['parent_stress_component_GPa'],
                stricter_geometry_pending_reasons=[],stricter_geometry_continuation_required=False,
                tensor_halfstep_relative_difference=strict['tensor_comparison']['relative_tensor_difference'],
                gamma_soft_mode_flag=strict['gamma_soft_mode_flag'],full_phonon_stability_verified=False,
                fracture_toughness=None,ionic_conductivity=None,validation_scope='strict_parent_numerical_elasticity_only',source=strict_file)
        qa=ROOT/f'results/server_snapshots/{phase}/elastic_QA.json'
        check=json.loads(qa.read_text()) if qa.exists() else None
        status='已过位移减半门限' if properties else '等待弹性/复核'
        if strict:status='严格GPU母体与两位移原始张量验收通过；未作全声子/韧性验证'
        if properties and properties.get('stricter_geometry_continuation_required'):
            status='位移检查通过；'+'/'.join(properties['stricter_geometry_pending_reasons'])+'待严格GPU复核'
        if check and not check.get('accepted') and not strict:status='门限失败：'+check.get('error','数值检查不通过')
        if phase=='Li2CO3' and registry.get('carbonate_native_continuation_failed'):
            status='原张量位移检查通过；严格母体已原始验收，24点独立应变GPU恢复待完成'
        if phase=='Li2CO3' and carbonate_elastic and not carbonate_elastic['elastic_properties_admitted']:
            properties=None
            status=f"严格母体24点已核验，最大张量互易误差{carbonate_elastic['tensor']['maximum_asymmetry_GPa']:.3f}GPa；当前模量待复核，历史结果单独保留"
        if phase=='Li2CO3' and carbonate_elastic and carbonate_elastic['elastic_properties_admitted']:
            properties=dict(carbonate_elastic['tensor']['properties'],source=registry['carbonate_complete24_strict_actual_raw_audit'],full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity=None)
            status = f"原设置24点通过；最大张量互易误差{carbonate_elastic['tensor']['maximum_asymmetry_GPa']:.3f} GPa"
            if carbonate_precision:
                for key, name in (("cut1150", "1150 eV"), ("kfine", "细 k 网格")):
                    control = carbonate_precision["controls"][key]
                    status += f"；{name}已审计{len(control['audited_indices'])}/24点"
                    if control["variant_tensor_passed"] is not None:
                        status += "且张量拟合通过" if control["variant_tensor_passed"] else "，张量拟合未通过"
            else:
                status += "；截断能及细 k 网格待验证"
            status += "；全声子和韧性待验证"
        if properties and properties.get('gamma_soft_mode_flag'):
            status+='；Γ软模待核实，未准入稳定0K候选'
        records.append(dict(phase=phase,polymorph_note=seed.get('polymorph_note'),elastic=properties,
            original_parent_elastic=original_properties if strict or (phase=='Li2CO3' and carbonate_elastic) else None,strict_elastic_raw_audit=strict,
            elastic_parent_scope=('strict_carbonate_finite_strain_parent_24_point_raw_audit' if phase=='Li2CO3' and carbonate_elastic and carbonate_elastic['elastic_properties_admitted'] else 'strict_GPU_parent_'+strict['parent_CONTCAR_sha256'] if strict else 'original_bulk_parent'),
            electronic_parent_scope='original_bulk_parent_not_silently_transferred_to_new_strict_cell',
            directional_elastic_derivation=directional.get(phase),
            additional_direct_vertical_initial_endpoint=direct_initial if phase=='Li3N' else None,
            additional_direct_vertical_final_endpoint=direct_final if phase=='Li3N' else None,
            additional_direct_vertical_NEB_path=direct_path if phase=='Li3N' else None,
            additional_direct_vertical_path_winding=direct_winding if phase=='Li3N' else None,
            additional_direct_vertical_frozen_energy_checks=direct_controls if phase=='Li3N' else None,
            actual_defect_path_symmetry_geometry_only=symmetry_by_phase.get(phase),
            actual_periodic_vacancy_graph_geometry_only=actual_LiF_graph if phase=='LiF' else None,
            original_geometric_candidate_graph_exact_integer_reaudit=integer_graphs.get(phase),
            legacy_symmetry_displacement_scope_correction=('The legacy actual_transformed_unwrapped displacement entries transform raw periodic endpoint representations. Use continuous_actual_atom_path in the current actual periodic graph audit for physical path displacement; original energies and forces are unchanged.' if phase=='LiF' and actual_LiF_graph else None),
            completed_generator_DFT_parity_audit=registry.get('LiF_symmetry_generators_complete_raw_audit') if phase=='LiF' else None,
            strict_LiF_endpoint_refinement_submission=registry.get('LiF_tight_endpoints_submission') if phase=='LiF' else None,
            additional_cross_orbit_sampled_profile_audit=registry.get('Li3N_cross_orbit_complete_raw_audit') if phase=='Li3N' else None,
            cross_orbit_endpoint_refinement_submission=registry.get('Li3N_cross_endpoint_refinement_submission') if phase=='Li3N' else None,
            cross_orbit_refined_endpoint_pair_summary=registry.get('Li3N_cross_refined_pair_summary') if phase=='Li3N' else None,
            cross_orbit_refined_endpoint_direction_probe=registry.get('Li3N_refined_endpoint_direction_probe_submission') if phase=='Li3N' else None,
            cross_orbit_refined_endpoint_negative_direction_raw_audit=registry.get('nitride_static_followup_raw_audit') if phase=='Li3N' else None,
            cross_orbit_negative_direction_escape_relaxation=registry.get('Li3N_escape_negative_endpoint_submission') if phase=='Li3N' else None,
            partial_alpha_negative_direction_precision_audit=registry.get('alpha_precision_three_settings_comparison') if phase=='Li3N' else None,
            strict_parent_new_NEB_submission=registry.get('Li2O_strict_parent_NEB_submission') if phase=='Li2O' else None,
            strict_parent_new_NEB_raw_audit=registry.get('Li2O_strict_parent_NEB_raw_audit') if phase=='Li2O' else None,
            strict_parent_80atom_NEB_raw_audit=oxide_size_file if phase=='Li2O' and oxide_size.get('complete_path_raw_audited') else None,
            strict_parent_new_NEB_numerical_control_submission=registry.get('Li2O_strict_parent_frozen_checks_submission') if phase=='Li2O' else None,
            strict_parent_actual_path_complete_frozen_numerical_audit=registry.get('Li2O_strict_parent_frozen_raw_audit') if phase=='Li2O' else None,
            strict_parent_actual_frozen_control_identity_audit=registry.get('Li2O_strict_parent_complete_frozen_identity_audit') if phase=='Li2O' else None,
            strict_parent_point_group_query_submission=registry.get('Li2O_strict_parent_generators_submission') if phase=='Li2O' else None,
            strict_parent_point_group_complete_energy_force_parity_audit=registry.get('Li2O_strict_parent_generators_complete_raw_audit') if phase=='Li2O' else None,
            strict_parent_actual_path_periodic_geometric_graph=registry.get('Li2O_strict_parent_actual_periodic_graph_audit') if phase=='Li2O' else None,
            strict_parent_periodic_graph_independent_validation=registry.get('Li2O_strict_parent_lifted_graph_independent_validation') if phase=='Li2O' else None,
            complete_alpha_negative_direction_precision_audit=registry.get('alpha_precision_complete_raw_audit') if phase=='Li3N' else None,
            cross_orbit_negative_direction_escape_raw_audit=(registry.get('Li3N_escape_negative_endpoint_complete_raw_audit') or registry.get('Li3N_escape_negative_endpoint_partial_raw_audit')) if phase=='Li3N' else None,
            strict_LiF_initial_endpoint_raw_audit=registry.get('LiF_tight_initial_endpoint_raw_audit') if phase=='LiF' else None,
            strict_LiF_final_endpoint_raw_audit=registry.get('LiF_tight_final_endpoint_raw_audit') if phase=='LiF' else None,
            strict_LiF_tight_paired_endpoint_audit=registry.get('LiF_tight_paired_endpoint_audit') if phase=='LiF' else None,
            strict_LiF_new_seeded_NEB_submission=registry.get('LiF_tight_seeded_NEB_submission_v1') if phase=='LiF' else None,
            larger_80atom_Li2S_path_raw_audit=registry.get('Li2S_size_NEB_complete_raw_audit') if phase=='Li2S' else None,
            larger_80atom_Li2S_frozen_numerical_controls_submission=registry.get('Li2S_size_frozen_checks_submission_v1') if phase=='Li2S' else None,
            Li2S_rotation_energy_force_raw_audit=sulfide_rotation_file if phase=='Li2S' else None,
            Li2S_matched_grid_frozen_size_raw_audit=sulfide_grid_file if phase=='Li2S' else None,
            ideal_beta_charged_starting_geometry_precision_raw_audit=registry.get('beta_charged_precision_complete_raw_audit') if phase=='Li3N' else None,
            ideal_beta_charged_initial_relaxation_submission=registry.get('beta_Li3N_charged_initial_relax_submission') if phase=='Li3N' else None,
            carbonate_elastic_recovery=dict(failed_source_raw_audit=registry.get('carbonate_strain18_failed_raw_audit'),
                fixed_cell_restart_submission=registry.get('carbonate_strain18_restart_GPU_submission'),
                remaining_isolated_array=registry.get('carbonate_finite_strain_remaining_isolated_array'),
                final_raw_audit_job=registry.get('carbonate_finite_strain_analysis_job'),
                failed_attempt_is_not_an_admitted_strain_point=True) if phase=='Li2CO3' else None,
            frozen_initial_saddle_energy_sensitivity=refined_controls if phase=='Li3N' else other_controls.get(phase),
            Li_contact_evidence=[r for r in contact.get('reactions',[]) if r.get('parent')==phase],
            Li_contact_interface_stability_validated=False,
            elastic_status=status,electronic=electronic.get(phase),
            ionic_transport_status=transport.get(phase,'尚未计算迁移路径'),
            imposed_transport_population=population_models['primary_models'].get(phase),
            transport_model='Li_vacancy_in_Li_containing_phase' if phase not in ['AgF','Ag2S'] else
                'Li_containing_heterointerface_or_explicit_insertion_composition_required',
            pilot_migration_barrier_eV=(pilot['forward_barrier_eV'] if phase=='Li2S' and pilot and pilot.get('force_converged') else
                refined_nitride['forward_barrier_eV'] if phase=='Li3N' and refined_nitride and refined_nitride.get('full_chain_force_0p005_gate_accepted') else
                nitride['forward_barrier_eV'] if phase=='Li3N' and nitride and nitride.get('original_pilot_force_gate_accepted') else
                fluoride['forward_barrier_eV'] if phase=='LiF' and fluoride and fluoride.get('original_pilot_force_gate_accepted') else
                oxide['forward_barrier_eV'] if phase=='Li2O' and oxide and oxide.get('full_pilot_force_gate_accepted') else None),
            pilot_migration_scope=('2x2x2_23atom_qminus1_original_fixed_parent_frozen_energy_cut_k_passed_stronger_path_force_size_network_pending' if phase=='Li2O' and phase in other_controls else
                '2x2x2_23atom_qminus1_original_fixed_parent_single_bulk_path_cut_k_size_network_pending' if phase=='Li2O' else
                '2x2x2_23atom_qminus1_single_bulk_path_not_size_or_network_validated' if phase=='Li2S' else
                'alpha_31atom_qminus1_refined_endpoint_snapshots_frozen_energy_cut_k_passed_stronger_path_force_size_3D_network_and_phase_stability_pending' if phase=='Li3N' and refined_nitride and refined_controls_passed else
                'alpha_31atom_qminus1_basal_actual_snapshots_with_refined_endpoints_force_rechecked_no_new_optimizer_run_cut_k_size_3D_network_pending' if phase=='Li3N' and refined_nitride else
                'alpha_31atom_qminus1_basal_original_force_gate_only_tight_precision_and_3D_network_pending' if phase=='Li3N' else
                '3x3x3_53atom_qminus1_frozen_energy_cut_k_passed_stronger_path_force_size_and_full_network_pending' if phase=='LiF' and phase in other_controls else
                '3x3x3_53atom_qminus1_single_bulk_vacancy_path_cut_k_size_and_full_network_pending' if phase=='LiF' else None),
            migration_barrier_eV=None,ionic_conductivity_S_cm=None,
            fracture_toughness=None,multiobjective_admitted=False))
    beta_path=ROOT/'results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json'
    polymorphs=[json.loads(beta_path.read_text())] if beta_path.exists() else []
    gamma_path=ROOT/'results/gamma_phosphate_strict_GPU_geometry_v1/analysis.json'
    gamma=json.loads(gamma_path.read_text()) if gamma_path.exists() else None
    gamma_elastic_file=registry.get('gamma_refined_all12_actual_raw_audit')
    gamma_elastic=json.loads((ROOT/gamma_elastic_file).read_bytes()) if gamma_elastic_file else None
    if gamma_elastic and not gamma_elastic['elastic_properties_admitted']:
        raise ValueError('Registered gamma finite-strain audit must be accepted')
    strict_alpha_path=ROOT/'results/alpha_Li3N_strict_GPU_native_raw_audit_v1/analysis.json'
    strict_alpha=json.loads(strict_alpha_path.read_text()) if strict_alpha_path.exists() else None
    polymorph_requests_path=ROOT/'results/polymorph_Li_hop_requests_v1/requests.json'
    polymorph_requests=json.loads(polymorph_requests_path.read_text()) if polymorph_requests_path.exists() else None
    beta_graph_path = ROOT / 'results/beta_Li3N_geometric_hop_coverage_v1.json'
    beta_graph = json.loads(beta_graph_path.read_bytes()) if beta_graph_path.exists() else None
    beta_class1_path = ROOT / 'results/beta_Li3N_class1_strict_endpoints_GPU_v1_submission.json'
    beta_class1 = json.loads(beta_class1_path.read_bytes()) if beta_class1_path.exists() else None
    if beta_graph:
        for name, digest in beta_graph['source_hashes'].items():
            if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"β-Li3N hop provenance changed: {name}")
    if beta_class1:
        manifest = (ROOT / 'deployment/beta_Li3N_class1_strict_endpoints_GPU_v1/manifest.json').read_bytes()
        if (hashlib.sha256(manifest).hexdigest() != beta_class1['manifest_sha256']
                or json.loads(manifest)['geometry_audit_sha256'] != hashlib.sha256(beta_graph_path.read_bytes()).hexdigest()):
            raise ValueError("β-Li3N class-1 queue submission does not match the audited geometry")
    ag=silver_reference()
    metal_directions_path = ROOT / 'results/metal_reference_cubic_directions_v1.json'
    metal_directions = json.loads(metal_directions_path.read_bytes()) if metal_directions_path.exists() else None
    if metal_directions:
        for name, digest in metal_directions['source_audits'].items():
            if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"Metal directional reference provenance changed: {name}")
    carbonate_graph_path=registry.get('carbonate_verified_hop_graph_v2')
    carbonate_graph=json.loads((ROOT/carbonate_graph_path).read_bytes()) if carbonate_graph_path else None
    phosphate_graph_path=registry.get('phosphate_polymorph_hop_coverage_v1')
    phosphate_graph=json.loads((ROOT/phosphate_graph_path).read_bytes()) if phosphate_graph_path else None
    sulfide_graph_path=registry.get('Li2S_80atom_periodic_graph_v1')
    sulfide_graph=json.loads((ROOT/sulfide_graph_path).read_bytes()) if sulfide_graph_path else None
    contact_volume_path=registry.get('Li_contact_product_volume_v1')
    contact_volume=json.loads((ROOT/contact_volume_path).read_bytes()) if contact_volume_path else None
    ag2s_recovery_path=registry.get('Ag2S_polymorph_relaxation_raw_audit_20261121')
    ag2s_recovery=json.loads((ROOT/ag2s_recovery_path).read_bytes()) if ag2s_recovery_path else None
    ag2s_restart_path = 'results/Ag2S_restart_py39_raw_20261124/Ag2S_restart_py39_raw_audit_20261124.json'
    ag2s_restart = json.loads((ROOT / ag2s_restart_path).read_bytes()) if (ROOT / ag2s_restart_path).exists() else {}
    composite_precision_path = ROOT / 'results/carbonate_cut_precision_raw_20261120/composite_kfine_sensitivity.json'
    composite_precision = json.loads(composite_precision_path.read_bytes()) if composite_precision_path.exists() else None
    (ROOT/'results/phase_property_matrix.json').write_text(json.dumps(dict(materials=records,additional_polymorphs=polymorphs,terminal_specified_paths=terminal_paths,
        Ag_metal_elastic_reference=ag,
        Li_Ag_conventional_direction_reference=metal_directions_path.relative_to(ROOT).as_posix()
            if metal_directions else None,
        carbonate_verified_representative_graph=carbonate_graph,
        carbonate_elastic_precision_evidence=carbonate_precision,
        carbonate_composite_kgrid_elastic_sensitivity_audit=composite_precision_path.relative_to(ROOT).as_posix()
            if composite_precision else None,
        AgF_shear_evidence=agf_shear,
        phosphate_polymorph_hop_coverage=phosphate_graph,
        Li2S_80atom_periodic_hop_geometry=sulfide_graph,
        Li_contact_product_volume_evidence=contact_volume_path,
        Ag2S_polymorph_recovery_audit=ag2s_recovery_path,
        Ag2S_restart_budget_raw_audit=ag2s_restart_path if ag2s_restart.get('audited_cases') else None,
        Li2O_matched_k_size_raw_audit=oxide_matched_path if oxide_size_gap is not None else None,
        pending_polymorph_geometry_audits=[gamma] if gamma and not gamma_elastic else [],
        gamma_finite_strain_elastic=dict(source_audit=gamma_elastic_file,properties=gamma_elastic['tensor']['properties'],
            database_calculation_id='DFT:L2:gamma_Li3PO4:finite_strain:job195252',
            cutoff_kpoint_tensor_sensitivity_verified=False,full_phonon_stability_verified=False) if gamma_elastic else None,
        carbonate_class2_specified_path=dict(source_audit=carbonate_file,forward_barrier_eV=carbonate['forward_barrier_eV'],
            reverse_barrier_eV=carbonate['reverse_barrier_eV'],size_convergence=False,complete_migration_network=False)
            if carbonate and carbonate['full_path_raw_accepted'] else None,
        additional_strict_seed_native_audits=[strict_alpha] if strict_alpha else [],
        restricted_Li_contact_source=str(contact_path.relative_to(ROOT)) if contact_path else None,
        carbonate_elastic_recovery_submission=(json.loads((ROOT/'results/carbonate_finite_strain_GPU_submission_v1.json').read_text())
            if (ROOT/'results/carbonate_finite_strain_GPU_submission_v1.json').exists() else None),
        gamma_elastic_recovery_submission=(json.loads((ROOT/'results/gamma_finite_strain_GPU_submission_v1.json').read_text())
            if (ROOT/'results/gamma_finite_strain_GPU_submission_v1.json').exists() else None),
        gamma_full24_rejected_raw_audit=registry.get('gamma_finite_strain_full24_raw_audit'),
        gamma_normal_force_refinement_submission=registry.get('gamma_normal_force_refinement_GPU_submission'),
        additional_polymorph_geometric_transport_requests=polymorph_requests,
        beta_Li3N_hop_coverage_audit=beta_graph_path.relative_to(ROOT).as_posix() if beta_graph else None,
        beta_Li3N_class1_endpoints_submission=beta_class1_path.relative_to(ROOT).as_posix() if beta_class1 else None,
        transport_input_population_evidence=population_models,
        restricted_Li_contact_reactions=contact.get('reactions',[]),
        best_SEI_material=None,best_mixture_fraction=None,full_stage1_complete=False),indent=2),encoding='utf-8')
    lines=['# 第一阶段物性证据表','',
        '| 相 | E / GPa | B/G | PBE采样带隙 / eV | 弹性状态 | 迁移计算 |',
        '|---|---:|---:|---:|---|---|']
    for row in records:
        p=row['elastic'];e=f"{p['E_GPa']:.3f}" if p else '—';bg=f"{p['B_over_G']:.5f}" if p else '—'
        gap=f"{row['electronic']['integer_filling_indirect_gap_eV']:.4f}" if row['electronic'] else '—'
        lines.append(f"| {row['phase']} | {e} | {bg} | {gap} | {row['elastic_status']} | {row['ionic_transport_status']} |")
    lines.extend(['','迁移输入的施加空位比例（分母为完美超胞中的 Li 位点）：','',
        '| 模型 | 完美 Li 位点数 | Li 空位比例 |','|---|---:|---:|'])
    for phase,model in population_models['primary_models'].items():
        count=model['pristine_Li_sites'];fraction=model['imposed_vacancy_fraction_per_Li_site']
        lines.append(f'| {phase} 主路径模型 | {count} | 1/{count} = {fraction:.4%} |')
    for model in population_models['additional_size_models']:
        count=model['pristine_Li_sites'];fraction=model['imposed_vacancy_fraction_per_Li_site']
        lines.append(f'| {model["phase"]} 大超胞尺寸检查 | {count} | 1/{count} = {fraction:.4%} |')
    lines.extend(['','这些数值由保留的输入结构计数核对；未新增量子计算或物性验收。它们是施加的缺陷模型，不是平衡空位浓度或载流子密度。AgF、Ag₂S 无本征 Li 位点，该比例不适用。'])
    if ag:
        lines.extend(['',f"面心立方 Ag 金属参照的原始张量与 V100 半步对照已验收并入库。VRH E 为 {ag['E_GPa']:.3f} GPa，B/G 为 {ag['B_over_G']:.5f}。该记录用于金属参照。"])
    if metal_directions:
        lines.extend(['', '| 金属参照 | E[100] / GPa | E[110] / GPa | E[111] / GPa | 最大方向半步差 |',
                      '|---|---:|---:|---:|---:|'])
        for row in metal_directions['metals']:
            values = [row['half_step']['directions'][key]['E_GPa'] for key in ('100', '110', '111')]
            change = max(row['directional_relative_displacement_change'].values())
            lines.append(f"| {row['metal']} | {values[0]:.3f} | {values[1]:.3f} | {values[2]:.3f} | {change:.1%} |")
    if carbonate_graph:
        levels=carbonate_graph['geometric_connectivity_at_barrier_cutoffs']
        lines.extend(['',f"Li₂CO₃ 三类代表路径已逐一核对原始轨迹与周期分支。在按各类较高的正反向势垒逐步纳入对称几何边时，{levels[1]['barrier_cutoff_eV']:.6f} eV 的筛选阈值已有原胞 a、b 方向平移，{levels[-1]['barrier_cutoff_eV']:.6f} eV 才得到单一三维网络。该阈值描述当前类别的几何连通，长程跳跃、尺寸和载流子统计仍待核验。"])
    if composite_precision:
        grids = composite_precision['grid_summary']
        shift = grids['16']['max_abs_E_z_change_GPa']
        ordering = '排序保持一致' if all(grid['same_E_z_order'] for grid in grids.values()) else '部分排序发生变化'
        lines.extend(['', f"以细 k 网格重新计算的 Li₂CO₃ 弹性张量复核了 "
            f"{len(composite_precision['comparisons'])} 个 LiF/β-Li₃N/Li₂CO₃ 三维构型与取向组合。"
            f"在完全粘结模型中，16³ 网格的厚度方向杨氏模量最大变化为 {shift:.6f} GPa，两种网格的{ordering}。"])
    if phosphate_graph:
        sg31 = phosphate_graph['phases']['SG31']
        gamma_hops = phosphate_graph['phases']['gamma_Pnma']
        barrier = sg31['verified_DFT_representatives'][0]['specified_path_barriers_eV']['forward_path_barrier_eV']
        sg31_min = sg31['periodic_geometry']['smallest_connected_class_sets']
        gamma_min = gamma_hops['periodic_geometry']['smallest_connected_class_sets']
        lines.extend(['', f"原 SG31 Li₃PO₄ 的第 0 类代表路径原始势垒为 {barrier:.6f} eV，该类几何边无法产生周期平移。"
            f"现有几何枚举中，SG31 的最小连通组合为 {sg31_min}，γ/Pnma 为 {gamma_min}，类别编号从 0 开始。"
            "SG31 已归档的筛选端点仍有超过 0.005 eV/Å 的残余力。两相的长程迁移动力学和绝对电导率均待验证。"])
    if sulfide_graph:
        count=len(sulfide_graph['nearest_shell_edges'])
        length=sulfide_graph['nearest_pristine_neighbor_length_A']
        rotation_note = '轴向旋转的冻结初态和鞍点对照已通过能量与力的一致性门槛。' if sulfide_rotation_passed else ''
        lines.extend(['', f"Li₂S 的 80 原子代表路径对应 {length:.5f} Å 最近邻跳跃。"
            f"原胞完整最近邻壳含 {count} 条去重周期边，三轴平移连通。"
            f"{rotation_note}完整动力学网络、尺寸收敛及绝对电导率仍待验证。"])
    if contact_volume:
        lines.extend(['', f"按 {len(contact_volume['reactions'])} 条已收录反应的实际晶胞，另表列出固相产物体积和锂消耗量。"
            "采用致密产物体积可加且完全留存的情景。实际产率、孔隙与产物贯通仍需核验。"
            f"数据见 {contact_volume_path}。"])
    if ag2s_recovery:
        lines.extend(['', '三种 Ag₂S 候选晶型的 GPU 续算已逐段核验原始结果。每种均跑到 160 段上限，力与应力同时收敛的门槛仍未通过。'])
        for key, report in ag2s_recovery['reports'].items():
            last=report['points'][-1]
            lines.append(f"- {key.replace('Ag2S_COD_', 'COD ')}：最大力 {last['maximum_force_eV_A']:.5f} eV/Å，"
                         f"最大应力分量 {last['maximum_stress_component_GPa']:.5f} GPa，弹性计算待母体收敛。")
    if ag2s_restart.get('audited_cases') and not ag2s_restart['pending_cases']:
        lines.extend(['', 'Ag₂S 三个晶型的 GPU 原始重启对照已验收。各用 8 次力评估时，连续弛豫发生 7 次几何更新，'
            '四段重启发生 4 次。连续组的残余应力与电子能均较低，残余力未一致改善，三支都仍未达到母体门槛。'
            f'数据见 {ag2s_restart_path}。'])
    if polymorphs:
        beta=polymorphs[0]
        lines.extend(['',f"另列理想满占位 β-Li₃N/P63/mmc：实际GPU原生两位移张量已核查，E={beta['properties']['E_GPa']:.3f}GPa、B/G={beta['properties']['B_over_G']:.5f}。不是部分占位实验晶体；α相迁移结果不能转用于β相。"])
    if beta_graph:
        lines.extend(['', f"理想 β-Li₃N 已枚举的三类短跳跃中，最小三维几何连通组合为 "
            f"{beta_graph['minimum_geometric_3D_class_sets']}。第 0 类的不稳定端点已提交双分支弛豫 "
            f"（作业 {beta_graph['class0_escape_Slurm_job']}）。"
            + (f"第 1 类端点已提交作业 {beta_class1['job']}。" if beta_class1 else '')
            + "有效迁移势垒和绝对电导率仍待验证。"])
    if gamma_elastic:
        values=gamma_elastic['tensor']['properties']
        lines.extend(['',f"γ-Li₃PO₄/Pnma 的24点有限应变张量已验收并入库。VRH 杨氏模量为 {values['E_GPa']:.3f} GPa，B/G 为 {values['B_over_G']:.5f}。张量 cut/k 和全声子稳定性待验证。γ相127原子空位模型已启动独立静态容量试算。"])
    elif gamma:
        last=gamma['stages'][-1]
        lines.extend(['',f"另列 γ-Li₃PO₄/Pnma（32原子）：两次严格GPU弛豫的实际XML已独立复核，最终残余力{last['max_force_eV_A']:.5f}eV/Å、最大应力分量{last['max_stress_component_GPa']:.5f}GPa；空间群62在0.001/0.01Å容差下保持。原生弹性因波函数分配失败退出；已保留现场并提交24点独立应变GPU分支，1050eV/k8x7x4不降低。结果未验收，不赋予E、B/G或迁移标签。"])
    lines.extend(['','表内 Li₃N 为 α/P6mmm，另列理想满占位 β/P63/mmc 参照。两者分别保存占位与输运标签。'])
    if agf_shear:
        low, high = agf_shear["HSE_PK2_shear_slope_range_GPa"]
        difference = agf_shear["HSE_tensor_halfstep_relative_difference"]
        job = agf_shear["fixed_parent_PBE_submission"]["job_id"]
        lines.extend(['', f"AgF 在 PBE 母体上的剪切复核为负。历史 HSE06 剪切斜率为 {low:.2f}–{high:.2f} GPa，"
                      f"全张量半步差为 {difference:.1%}，未通过。"])
        fixed = agf_shear["fixed_parent_PBE_raw_audit"]
        if fixed:
            current = fixed["PBE_on_HSE_parent"]
            lines.append(f"作业 `{job}` 的三个独立静态点已通过原始数据复核。PBE 在冻结 HSE06 母体上的自由能剪切曲率和 "
                         f"PK2 剪切斜率分别为 {current['free_energy_curvature_GPa']:.3f} 和 "
                         f"{current['PK2_shear_slope_GPa']:.3f} GPa。该对照支持 PBE 剪切失稳对两种母体几何均成立，"
                         "完整 HSE06 张量及匹配采样下的泛函差异仍待验证。")
        else:
            lines.append(f"冻结 HSE06 母体的 PBE 对照作业 `{job}` 已提交。")
    lines.extend([
        '', 'E 是刚度指标，B/G 是延展性代理，带隙也不等于电子电导率。刚性解理功另列在 rigid_cleavage_summary.md，不作为真实断裂韧性；指定路径试算与充分验证的迁移网络、电导率分开保存，当前不能给出最佳材料或配比。',
        '', 'Li接触0K反应能见下方受控路线记录；未通过参照精度检查的反应保持为空。',
        '', '27个无真空周期LiF/Li₂S原子结构的模型Cij已完成并保留全部原始数据；独立物理力/应力/应变张量复核见periodic_binary_elastic_contract_audit.md。三组周期构型的中性DFT查询与三模型GPU比较均已完成；首个50原子体系1250/1450eV同k截断检查通过，密k步骤在16GB V100退出139，保留已闭合结果；只有失败步骤迁P40；实际XML独立核查已通过，密k相对基准的最大应力差0.000371GPa、力分量差0.0000533eV/Å。冻结几何最大力仍为0.10612eV/Å，尚需弛豫及最终几何精度复核。尚无多相DFT Cij结果。冻结构型能量/力/应力不等于独立DFT弹性张量。',
        '', 'Li₂S保留23原子旧路径的0.356439 eV势垒和80原子新路径结果；不将该数值当作原文异质界面路径或绝对电导率。AgF/Ag₂S没有本征Li，不生成虚构的Li空位或用Ag扩散代替Li输运。'])
    if directional:
        lines.extend(['','方向刚度派生量及两位移敏感性见 [原始单相方向刚度](bulk_directional_elastic_v2/summary.md)。逐核实际OUTCAR/XML；未新增DFT标签或断裂韧性。Ag₂S与Li参照部分方向变化约5.2%/10.7%，原张量整体门槛不自动认证每个方向的精度。严格母体几何续算仍独立待验收。'])
    if polymorph_requests:
        lines.extend(['','理想β-Li₃N和γ-Li₃PO₄另有3类/4类独立几何迁移请求，见 [晶型迁移候选](polymorph_Li_hop_requests_v1/summary.md)。保留完整周期边与对称重数；β相已有端点弛豫，γ相已启动静态容量试算。两种晶型分别保留各自的输运证据。'])
    if direct_initial and direct_initial['endpoint_accepted']:
        lines.extend(['',f"α-Li₃N直接基面位点之间的跨层候选另有一个实际初端点通过验收：31原子、q=-1、NELECT110、空位8、Fmax={direct_initial['max_force_eV_A']:.5f}eV/Å。该单端点审计不提供完整跨层势垒；固定晶胞带电缺陷的应力不作为中性体相零压参考。"])
    if direct_path and direct_winding and direct_path['full_pilot_force_gate_accepted']:
        lines.extend(['',f"α-Li₃N指定直接跨层路径已从五个末次DFT调用和两个端点独立核验：正/反试算势垒{direct_path['forward_barrier_eV']:.8f}/{direct_path['reverse_barrier_eV']:.8f}eV，重建CI最大力{direct_path['reconstructed_CI_fmax_eV_A']:.8f}eV/Å。实际Li轨迹沿−c，原输入声明+c的半超胞分支差异单独保留；在实际初端点0.001Å容差的对称操作下核查了反向几何对应，未独立重算+c路径。冻结cut/k检查已另提交，尚未完成；未验证尺寸、完整动力学网络或α相稳定性，无绝对电导率。"])
    elif direct_final and direct_final['endpoint_accepted']:
        lines.extend(['',f"直接跨层末端点也已独立验收，空位9、Fmax={direct_final['max_force_eV_A']:.5f}eV/Å。两端已完成成对准入，GPU跨层NEB已在P40排队，仍需实际轨迹和势垒验收，不能用两端等能代替势垒。"])
    if strict_alpha:
        values=strict_alpha['properties']
        lines.extend(['',f"α-Li₃N的新严格中性晶胞两位移张量另已数值验收，E={values['E_GPa']:.3f}GPa、B/G={values['B_over_G']:.5f}；上表仍保留原母体数值，迁移试算也仍属原固定晶胞。新旧原始输出均有约2.1THz的Γ点虚频，故正定Cij不等于稳定0K极小值；该相暂不准入稳定候选排名。"])
    labels={'AgF_Li_reduction':'AgF + Li → Ag + LiF','Ag2S_Li_reduction':'Ag₂S + 2Li → 2Ag + Li₂S',
        'Li3PO4_Li_reduction_to_phosphide':'Li₃PO₄ + 8Li → Li₃P + 4Li₂O',
        'Li2CO3_Li_reduction_diamond_witness':'Li₂CO₃ + 4Li → 3Li₂O + C（金刚石）'}
    if contact:
        lines.extend(['','受控0K电子反应能（eV/配平反应）：',''])
        for reaction in contact.get('reactions',[]):
            value=reaction['delta_E_eV_reaction'];text=f'{value:.5f}' if value is not None else '未取得通过精度门槛的全部参照'
            lines.append(f"- {labels.get(reaction['id'],reaction['id'])}：{text}")
        lines.extend(['','这些是指定PBE/PAW、结构与数值协议下的电子反应能，未包含有限温度自由能或实际成膜速率。金刚石仅是显式选定的碳产物，不代表真实SEI碳形貌；一条路线不构成完整界面稳定性结论。'])
    (ROOT/'results/phase_property_matrix.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Built eight-phase evidence matrix; no final multiobjective selection')

if __name__=='__main__':main()
