"""Record actual submitted scope and explicitly unmaterialized physical dependencies."""
import hashlib,json,sqlite3
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    receipt=json.loads((ROOT/'results/sei_continuous_GPU_20261116_submission.json').read_bytes())
    progress=json.loads((ROOT/'results/terminal_cohort_collection_20261116/progress.json').read_bytes())
    connection=sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')
    integrity=connection.execute('PRAGMA integrity_check').fetchall();foreign=connection.execute('PRAGMA foreign_key_check').fetchall()
    assert integrity==[('ok',)] and foreign==[]
    tables=[r[0] for r in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")]
    counts={t:connection.execute('SELECT count(*) FROM "'+t+'"').fetchone()[0] for t in tables};connection.close()
    backlog=[
        dict(property='未闭合母体与数值精度',status='submitted',job=196891,ready_tasks=receipt['repair_tasks'],dependency='原始失败原因已逐项记录；修复结果仍须独立审计'),
        dict(property='完整松弛离子弹性张量、B/G/E、泊松比、弹性各向异性',status='submitted',job=196891,ready_crystals=receipt['elastic_parents'],ready_points=receipt['elastic_points'],dependency='先完成参考点，异常退出时其余对照暂停；四点均通过后才拟合/准入派生性质'),
        dict(property='原有碳酸锂加严弹性、Li2O大超胞迁移端点',status='existing_GPU_jobs_retained',jobs=[196547,196738],dependency='实际原始收敛与终态审计'),
        dict(property='gamma-Li3PO4端点、beta-Li3N端点方向稳定性',status='existing_GPU_jobs_retained',jobs=[196733,196888],dependency='gamma需同节点两GPU；beta方向探针不能代替完整Hessian'),
        dict(property='形成能、凸包与Li接触稳定性全覆盖',status='not_fully_submitted_requires_consistent_references',dependency='同PAW/XC的完整元素及竞争相参照；已有四个0K反应证据不能代表所有相/界面'),
        dict(property='全布里渊区电子带隙、DOS、电子绝缘',status='not_fully_submitted',dependency='现有Level1只验收采样本征值；需带隙专用k点、展宽、必要的SOC/HSE对照'),
        dict(property='全声子稳定性与热力学自由能',status='not_fully_submitted',dependency='合格母体、超胞/位移/q点收敛；原生弹性附带的Gamma信息不能代替全声子谱'),
        dict(property='Li缺陷形成、完整跳跃网络与CI-NEB',status='partly_submitted_not_complete',dependency='稳定缺陷端点、等价跳跃识别、超胞与势垒精度；无Li功能相需插锂/界面模型，不能定义本征Li空位'),
        dict(property='跃迁频率、扩散系数、迁移率与绝对离子电导率',status='not_fully_submitted',dependency='稳定端点/鞍点振动、载流子浓度、关联因子及网络，或统计收敛的AIMD；不能由单一路径势垒直接填值'),
        dict(property='解理能、抗裂与断裂韧性',status='not_fully_submitted',dependency='稳定母体、晶面/厚度/真空/表面弛豫收敛及断裂模型；B/G只为经验延展性指标'),
        dict(property='二元/三元比例、晶界、分层与界面贯通输运',status='not_fully_submitted',dependency='完成核心单相审计、确定相容界面模型/化学计量/应变参照；现有39个复合几何候选不是DFT物性'),
        dict(property='被隔离或缺完整坐标的结构、有机/聚合物及合金扩展',status='not_submitted_as_qualified_crystal_labels',dependency='占位/坐标与独立计算路线仍需核实；不得凭化学式制造晶体坐标')]
    report=dict(checked_utc=datetime.now(timezone.utc).isoformat(),submission=receipt,completed_source_reviews=len(progress),accepted_in_review=sum(r['state'] in ('retained_accepted_raw_audit','raw_audit_accepted') for r in progress),new_accepted_parents_registered=78,additional_prior_recovery_sources_accepted=6,database_integrity=integrity,database_foreign_key_errors=foreign,database_table_counts=counts,property_backlog=backlog,all_SEI_parameters_finished=False,all_SEI_parameters_submitted=False)
    (ROOT/'results/continuous_SEI_scope_and_remaining_dependencies_20261116.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    lines=['# SEI 连续 GPU 队列与补算原因（2026-11-16）','',f"实际 Slurm 作业：196891，最多6个单GPU工作进程，内部{receipt['internal_tasks']}项任务。没有指定节点/显卡编号，不独占节点；所有DFT使用已批准GPU可执行文件。",'',f"本轮复核91个正常结束源作业：84个通过原始审计，7个数值问题已单独补算。数据库新增72份已验收母体；完整性及外键检查通过。",'','## 本次已提交','', '- 17项进程/求解器/优化失败修复：9项VASP137、2项ZHEEV、1项ZHEGV、2项ZBRENT、2项139及alpha-Li3N内存压力恢复。','- 7项正常结束但数值不合格：5项自由能/外推能语义门槛、2项最终k点门槛（其中1项同时含展宽问题）、1项最终截断能门槛；部分原因重叠。','- 108个已验收晶体，各4个原生松弛离子弹性点，共432点：0.015/0.0075Å位移、+100eV截断能、加密k点。','', '## 原因与处理','', '| 证据 | 处理与验收边界 |','|---|---|', '| ZHEEV/ZHEGV求解失败 | 对应材料改用All及TIME=0.05；保留PBE/PAW模型，结果重新审计，不把算法替换视为已修复。 |','| ZBRENT优化失败 | 更严格电子收敛、小步长、每次2个离子步后重启；两个连续力/应力门槛后再做独立静态验证。 |','| 137与很高的MaxRSS | 原始Slurm内存记录已保存。支持内存压力排查，不能逐项等同于已证明OOM；采用短段进程释放内存。 |','| 139 | 保留原始输入/日志，使用独立TCP传输诊断；信号11的底层原因尚未证明。 |','| 展宽语义门槛未通过 | 仅相关5例减小SIGMA至0.01；仍检查自由能与外推能差，不满足即停止准入。 |','| 最终cut/k未达标 | 从已失败的更严格精度开始继续，扩大搜索，避免相同输入盲目重跑。 |','', '算法说明参考 [VASP ALGO](https://vasp.at/wiki/ALGO) 和 [POTIM](https://vasp.at/wiki/POTIM)。这些是数值修复依据，不能替代项目原始DFT数据。','', '## 仍未全部提交的依赖','', '| 性质 | 实际状态/前置条件 |','|---|---|']
    lines=[line.replace('数据库新增72份','数据库新增78份（其中随后核验6份）').replace('108个已验收晶体','114个已验收晶体').replace('共432点','共456点') for line in lines]
    index=lines.index('## 原因与处理');lines[index:index]=['- 2项额外的晶胞残余应力卡滞恢复：EDIFFG=0，关闭按力提前停止，外层要求连续两次力与应力同时通过。','']
    index=lines.index('## 仍未全部提交的依赖');lines[index:index]=['补充根因：Li2O与beta-Li3N的末4段均只执行1个离子步，输出提前停止信息，CONTCAR逐字节不变，残余应力分别0.057060/0.051974GPa。所有本次待启动变胞修复包现统一使用EDIFFG=0，由外层验收。参考 [VASP EDIFFG](https://vasp.at/wiki/EDIFFG)。','', 'Li2O另一晶型的审计误拒已修复：344/670个八位小数权重求和偏差1.23e-6/1.30e-6，均在逐项舍入误差界内；保留原值，未归一化。原始3组数据通过，篡改权重和缺失权重的6组反例均拒绝，没有为此重跑DFT。','']
    lines += ['| '+b['property']+' | '+b['status']+'；'+b['dependency']+' |' for b in backlog]
    lines += ['', '完整电导率、真正断裂韧性及多相最优比例尚未得到；本报告不声明全部完成或全部提交。连续进程会执行已经物化的清单，未物化的依赖项仍须完成建模与审计后追加。','', '提交回执：`results/sei_continuous_GPU_20261116_submission.json`；源失败清单：`results/cohort_failure_inventory_20261116.json`；数值原因：`results/terminal_numerical_causes_20261116.json`；并发/输入验证均保留在results目录。']
    (ROOT/'results/SEI_continuous_GPU_and_cause_repairs_20261116.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    registry=ROOT/'config/job_registry.json';cfg=json.loads(registry.read_bytes());cfg['continuous_GPU_SEI_properties_20261116']='results/sei_continuous_GPU_20261116_submission.json';registry.write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    continuation=ROOT/'CONTINUE.md'
    with continuation.open('a',encoding='utf-8') as output:output.write('\n### 20261116连续GPU补算队列\n- Real Slurm196891 array0-5%6,456 internal tasks:24 cause-specific repairs and432 native elastic points/108 raw-audited parents. SharedsingleGPU/allnodes/noGPUindex restriction, per-driver resource accounting. Atomic claims, reference-dependency failure gate, terminal scheduler proof for interrupted claims; concurrency and source/charge/geometry/control validation passed.\n- Completed91 cohort sources collected:84accepted/7numerical repairs.72 new parent records registered; DB rebuilt/integrity+FK passed. New numericalSIGMA.01 where free/E0gate fails; cut/k failures start from failed finer values; native controls require reference exit0. No automatic scientific admission.\n- See results/SEI_continuous_GPU_and_cause_repairs_20261116.md and continuous_SEI_scope_and_remaining_dependencies_20261116.json. Do not claim allproperties submitted/completed: fullphonons/hoppingnetwork/absoluteconductivity/fracture/composites still need frozen physical models. Existing coreGPU jobs retained. Prior recovery arrays collected separately this turn; audit and append eligible followups next.\n')
    with continuation.open('a',encoding='utf-8') as output:output.write('\n### 20261116最终发布覆盖前述队列数量\n- Authoritative receipt now482 tasks:26 repairs +456 native points/114parents. Six additional prior recoveries admitted, total78new parents this turn. Pending variable-cell repairs useEDIFFG0/external simultaneous force+stress gates after raw one-step/no-change plateau diagnosis. Originaldriver already stopped solely onforce; do not repeat this pattern.\n- Fixed printed-k-weight normalization using exactDecimal rounding interval. Real344/670point outputs accepted; missing/corruptweights rejected. Source196741 not rerun. Database rebuilt after six further source registrations. See prior_recovery_cause_diagnostics_20261116.json and electronic_weight_rounding_validation_20261116.json.\n')
    print(json.dumps(dict(database_integrity='ok',table_counts=counts,all_properties_finished=False,queued=receipt['internal_tasks'])))
if __name__=='__main__':main()
