"""Record independently collected point 21 and a real dependent archive job."""
from pathlib import Path
from datetime import datetime, timezone
import ast, hashlib, json, subprocess

ROOT = Path(__file__).resolve().parents[1]
def load(p): return json.loads((ROOT / p).read_text(encoding='utf-8-sig'))
def save(p, value): (ROOT / p).write_text(json.dumps(value, indent=2, ensure_ascii=True) + '\n', encoding='utf-8')
def sha(p): return hashlib.sha256((ROOT / p).read_bytes()).hexdigest()

def main():
    report_dir = 'results/interim_closed_strain_audits/gamma_phosphate_finite_strain_GPU_v1/job_195129/'
    local = load(report_dir + 'local_validation.json')
    assert local['closed_points'] == 23 and local['missing'] == [22]
    assert not local['full_tensor_accepted_in_Slurm_report']
    assert local['new_points'][0]['source_job'] == 195108
    now = datetime.now(timezone.utc).isoformat()
    scheduler = subprocess.check_output(['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12', 'battery-server',
        'scontrol show job 195123 -o; sacct -j 195108,195129,195130,195116,195123 --format=JobIDRaw,State,ExitCode,Elapsed -n -P'], text=True)
    assert 'JobId=195123 ' in scheduler and 'afterany:195116' in scheduler
    for job in (195108,195129,195130): assert str(job)+'|COMPLETED|0:0|' in scheduler
    (ROOT / report_dir / 'scheduler_accounting.txt').write_text(scheduler, encoding='utf-8')
    scripts = ['scripts/archive_Level1_parent_native_case_v1.py','scripts/archive_Level1_parent_native_case_v1.sbatch']
    ast.parse((ROOT / scripts[0]).read_text(encoding='utf-8-sig'))
    remote = subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',
        'sha256sum <HPC_ROOT>/sei_inverse_design/scripts/archive_Level1_parent_native_case_v1.py <HPC_ROOT>/sei_inverse_design/scripts/archive_Level1_parent_native_case_v1.sbatch; bash -n <HPC_ROOT>/sei_inverse_design/scripts/archive_Level1_parent_native_case_v1.sbatch'],text=True)
    for p in scripts: assert sha(p) in remote
    receipt = dict(checked_utc=now, source_GPU_job=195116, metadata_archive_job=195123,
        dependency='afterany:195116', archive_execution_completed=False, scientific_case_accepted=False,
        purpose='Capture terminal native raw outputs, failures, host certificate and original public calibration evidence',
        archive_runs_in_Slurm=True, DFT_runs_on_GPU_only=True, licensed_PAW_payload_excluded=True,
        local_AST_and_remote_bash_syntax_passed=True, deployed_script_SHA_verified=True,
        scripts={p:sha(p) for p in scripts}, scheduler_snapshot=report_dir+'scheduler_accounting.txt')
    save('results/LiCl_Level2_terminal_archive_submission.json', receipt)
    registry = load('config/job_registry.json')
    registry.update(gamma_finite_strain_interim_raw_audit=report_dir+'report.json',
        gamma_finite_strain_closed_points=23, gamma_finite_strain_missing_points=[22],
        LiCl_Level2_terminal_archive_submission='results/LiCl_Level2_terminal_archive_submission.json',
        LiCl_Level2_terminal_archive_job=195123)
    save('config/job_registry.json', registry)
    validation = load('results/crystal_database_v1/current_validation.json')
    # This checkpoint does not rebuild or modify the scientific database.
    assert sha('results/crystal_database_v1/sei_crystal_phases.sqlite') == validation['database_sha256']
    validation.update(checked_utc=now, gamma_finite_strain_closed_points=23,
        gamma_finite_strain_missing_points=[22], gamma_full_tensor_accepted=False,
        gamma_point21_actual_raw_and_GPU_audited=True, LiCl_Level2_terminal_archive_job=195123,
        LiCl_Level2_terminal_archive_execution_completed=False,
        database_file_byte_identical_this_checkpoint=True)
    save('results/crystal_database_v1/current_validation.json', validation)
    save('results/crystal_database_v1/gamma23_and_native_archive_validation_20261107.json', validation)
    note = '''# 最新：γ应变23/24原始验收；LiCl native结束自动归档195123已提交

CHECKED_UTC。持续目标active，科学任务没有取消/重启。γ点21 actualsource195108已COMPLETED0:0/01:36:07；独立metadata分析195129和逐点归档195130均COMPLETED0:0。现用既有collect_closed_strain_points_v1.py实际下载并核ZIP长度SHA、frozenmanifest、真实XML/CONTCAR/input hashes、正常GPU结束、全SCF、PAW/neutral152e/32atoms、固定strain胞/导数。点21 Fmax=.002421971011738167eV/A过.005门槛。完整新证据results/interim_closed_strain_audits/gamma_phosphate_finite_strain_GPU_v1/job_195129；已闭23/24，missing22，fulltensoracceptedFalse，不能插值或提前给Young。点22已自动RUNNING gpu03，最后核约11min；LiOH source195114仍RUNNING约58min。

新增scripts/archive_Level1_parent_native_case_v1.py与.sbatch，真实Slurm metadatajob195123依赖afterany:195116，当前PENDINGDependency；195116四组LiCl native仍PENDINGPriority，未产生新Cij。这不是新CPU科学作业：所有DFT仍GPU，归档只在Slurm node3。终态归档器用实际scontrol确认精确sourcejob/name/terminal；保存冻结输入、源batchlog、闭合与失败阶段公开raw、原host/binary绑定certificate snapshot及原始Li2S校准报告/实际XML/OUTCAR/GPU证据/公开校准package。逐闭合record spec/XML/OUTCAR/POSCAR SHA验证；早期失败保留package/log及部分public输出，不冒充完成。排除POTCAR/WAVE/CHG等，resolved路径须在ROOT内；scientific_case_accepted恒False，独立科学验收另做。lastpatch已部署，localAST+remote bash-n、两脚本SHA一致验证通过，尚未执行真实新case归档，不能称执行验收完成。receipt results/LiCl_Level2_terminal_archive_submission.json独立保存，不修改已被SQLrequest SHA绑定的原195116提交receipt。future需执行独立native rawauditor，当前尚未写该专用auditor。

registry更新γ23及新archivejob；current_validation与gamma23_and_native_archive_validation_20261107.json记录准确范围。SQL文件字节SHA仍bee69f4eb9314834a67d4693e43b371fe48fbf1bb0a41d3a7d42205754f1c0b4，未重建/未插入property；仍15calc/93property/33geometry。单个strain未独立挂成完整弹性观测。三机此前实际ps全活跃，P40/V100既有队列继续，无CPU DFT fallback。MP用户已有权限，但位置问题仍等已有答复，不重复追问或聊天接收密钥；Li2SO3完整坐标仍缺，35/36公式覆盖不变。

下一步优先γ最后22闭合后完整24点真实拟合/QA（不保证必然过Born）、LiOH L1/plus_escape/alpha中性弛豫/beta/LiF/O4queries闭合以及LiCl195116实际启动和native raw审计。完整SEI项目未解决、无最佳配比/绝对σ/断裂韧性终结果，goal不得complete。本checkpoint之后执行WebDAVbackup并核results/backup_receipt.json；历史如下。

'''.replace('CHECKED_UTC', now)
    continue_path = ROOT / 'CONTINUE.md'
    continue_path.write_text(note + continue_path.read_text(encoding='utf-8-sig'), encoding='utf-8')
    print(json.dumps(dict(gamma_closed_points=23, missing=[22], archive_job=195123, database_unchanged=True)))

if __name__ == '__main__': main()
