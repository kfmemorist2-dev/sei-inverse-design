# 持续执行恢复点：GPU 迁移与引用方法核对

最新更新：2026-11-05 上午（北京时间）。用户持续目标保持 active，第一阶段尚未解决，不得标为完成。

## 最新授权，覆盖旧记录

- 新增专用 V100/P40 使用项目后台队列，主服务器计算使用 Slurm。
- 用户要求实际使用 GPU，禁止在 GPU 节点/专用机新提交 CPU-only 科学任务；必要线程、构建、打包和控制是辅助工作。
- 专用机本项目最高优先级，可停其他项目；已停 V100 1 个、P40 7 个已识别科学 worker，并停止其自动重启服务/指定 cron，保留检查点和恢复资料。
- 用户随后明确可取消主机 GPU 分区的 CPU-only 作业，已取消 194746、194768_0..3、194772_0..1；主机普通 CPU 分区作业和实际申请 GPU 的原有作业均保留。旧 CONTINUE 的“不能取消任何主机作业”不再适用上述已授权范围。
- 主登录节点零计算；编译/打包/解析在普通 CPU Slurm 分区，GPU 科学任务必须 gres/gpu:1。无人工时间/内存限制。

## 方法追溯已落地

详见 docs/cited_computational_methods.md 和 config/paper_protocol.json。SI ref8 He2017（10.1038/ncomms15893）：AIMD、Einstein MSD、NE 电导率和协同迁移。SI ref22 Li2018（10.1038/s41524-018-0100-0）正文和 SI 已从 Caltech 作者档案取得：PBE/PAW500eV、1e-6eV、0.01eV/A、96原子；准静态剪切/拉伸约1%步进、其余五应变分量弛豫、残余应力<0.1GPa。

补充 de Jong2015（10.1038/sdata.2015.9）的24点、±0.5%/±1%单相力学方法，**不是已确认原文直接引用**。原文多晶力学实际是 Atomsk/ASE/SevenNet 30A盒、400K NPT50ps、0K淬火、小应变Cij/VRH，不得称为纯单晶DFT原始标签。

原文写 PBE 但 SI ref4 是 Heyd–Scuseria2004，已记录引用矛盾；保留文字明确的PBE基线，不能默改HSE。原作者逐项输入和脚本仍未获取；公共上游SevenNet/InterOptimus出版日前commit已归档但不冒充作者代码。部分PMC下载是验证码页，manifest已修正科学内容状态；He出版商全文已验证，Li2018两份PDF已验证哈希。

transport_analysis.py 实现固定体积、已展开周期坐标的多起点 Li 自扩散、NE估计与Li集体位移。显式物理体积/离子数/温度/电荷/方向/漂移；不减去Li自身平均位移；多物种总电导率未实现，生产准入始终false。3项物理测试与原17项共20项通过。还没有实际经统计验证的电导率。

## 当前 GPU 计算链

主服务器项目 <MAIN_SERVER_ROOT>/sei_inverse_design，SSH battery-server。

1. GPU版VASP编译作业194783已完成。server-only runtime/vasp_gpu_nvhpc245_cu124_v3/source/bin/vasp_std；SHA78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698。许可源码/PAW/二进制不导出本地/云端。
2. NVHPC24.5+共享CUDA12.4，编译cc89，主分区实际gpu01是RTX4080（Slurm标签4090不准）。独立OpenACC核函数1024项通过。编译节点没有/usr/local/cuda，必须共享NVHPC路径；OpenMPI用comm_libs/12.4/openmpi4/openmpi-4.1.5明确版本。
3. 前几次GPU对照失败原因均已保留：194781无build报告、194785缺libqdmod路径、194788缺OPAL_PREFIX、194789 singleton初始化挂起后仅取消该自有尝试；194792段错误。诊断194793用最小MPI+GPU测试复现，gdb定位osc_ucx初始化libcudart崩溃，不是DFT收敛错误。环境路径修复，单节点mpirun -np1 + plm rsh + pml ob1 + btl self,vader + osc pt2pt + coll ^hcoll。
4. **新对照194794已进入实际GPU DFT迭代**。必须检查 reports/VASP_GPU_backend_parity.json accepted=true 和 runtime/VASP_GPU_approved.json 才算数值后端获准，不可仅依据编译或GPU核测试。
5. 194794对照普通Li2S/cut650、位移中性结构、q=-1空位endpoint，能量1e-4eV/atom、力1e-3eV/A、应力0.01GPa。全部SCF收敛且通过后才写批准文件。HSE和完整GPU弹性流程不在此认证范围。
6. **194786 GPU CI-NEB恢复**、**194787 array0-5%1 GPU四端点/两registry恢复**已排队，最新Dependency=afterok:194794。若194794失败，依赖会等候；修复后把依赖改为新成功候选ID，不能取消重投制造重复。worker还独立检查批准文件/二进制SHA/电荷。
7. 194786使用已保留7图像继续CI，绝不重新直线插值；原始端点校验和PAW字节检查仍执行。194787在campaigns/GPU_migration_resume_v1创建全新attempt，不覆盖取消前raw。

## 检查点迁移完整性

194779（r1）完成恢复：migration_checkpoints/job_194779_r1，已全部下载results/migration_checkpoints。LiF两个端点各7已闭合SCF帧、Li3N10/12帧；保留原NELECT268/110与q=-1。两registry保持原中性POSCAR；Li2S恢复climb.traj最后完整7帧，precondition已收敛。

scripts/audit_GPU_migration_checkpoints.py本地读取验证7项全部通过，results/GPU_migration_geometry_audit.json。LiF空位0/18，Li3N空位8/16；Li3N最大Li指派位移约0.50A，最终弛豫后仍须再审计。NEB端点偏离原最低点<6.1e-8A。不产生已收敛端点、能垒或电导率标签。

## 专用GPU实际新计算已完成

- P40 zeroP_foundation_8phases_v2_20261105 与 V100 zeroP_FT_8phases_v2_20261105 全8相已完成，实际cuda:0，无CPU回退。首次v1因nvidia-smi单位解析失败，已留失败证据，v2修复为nounits。V100每次重新执行3×60s健康门槛，无ECC/Xid。
- 每模型独立全晶胞零压弛豫，再24点Green–Lagrange工程应变与PK2应力、离子弛豫；与先前固定DFT晶胞导数不同。
- 原始文件和tar.gz均已下载到results/dedicated_hosts；汇总results/zero_pressure_elastic_comparison.json/.md。foundation LiF E82.294、Li2S65.584；FT LiF114.809、Li2S79.476GPa。FT Li2O131.405、Ag2S18.336仍较独立DFT偏约18/20%，不能准入全体系多相MD。
- foundation Li2CO3张量非对称0.618GPa超过0.5限，判未通过；其它模型“内部数值通过”不代表DFT精度。AgF模型正定不能推翻DFT负C44。
- 停其他项目控制记录已下载results/resource_migration_20261105T002155Z/{V100,P40}。后台服务/cron备份在远端priority_history对应时间戳，可恢复但未经用户释放优先级不要重启。

## 最新独立科学结果

- 已通过半位移弹性QA的SEI增至5个：LiF E114.566，Li2S79.379，Li2O160.531，alpha-Li3N84.807，**Ag2S22.933GPa，B/G3.03568**；另Li金属参照9.947。Ag2S张量半步差1.182%，minC3.280GPa；全声子未验证。
- Li3N是SG191，不是原表SG194；AgF PBE C44=-0.979/-1.252GPa，不纳入可信E。独立HSE诊断194775仍在普通CPU node05执行，不动。
- Li2CO3/Li3PO4 194712_6/7仍ordinaryCPU运行，194714_6/7 QA依赖等候。
- LiF/Li2S50原子中性固定层界面194716/194717完成，27离子步，移动原子fmax0.035511eV/A，E=-223.3158016eV。固定层反力最大约0.72不能误当移动自由度未收敛。界面能还需匹配受应变参考。
- bundle_checkpoint.py已支持该interface直接leaf布局的result.json+闭合XML，**新归档194795**等待完成后collect_checkpoint_bundles.py再次下载确认确有interface_*.zip；194784的23档案无此界面，不能宣称已备份该raw。
- 解理Li2S8/10A已收集并分析：W10=1.2244303J/m2，8→10差0.00009209；LiF W6=0.6325767，4→6差0.00080345。W单裂面ΔE/A，已含双新表面；不是Gc/断裂韧性。
- AgF/Ag2S与Li配平反应0KPBE能-4.03227/-3.86099eV，带隙/HSE等较早证据在历史文件；都不代表成膜动力学或电子电导率。
- 27配比slab仍含真空，不得当致密3D RVE；尚未做dense periodic双界面结构、三元、晶界/多晶精确原文复现。多相性能不能单相加权冒充计算。

## 下一步具体工作

1. live看194794三个对照，先解决GPU真实DFT parity；通过后确认194786/194787启动且实际GPU显存/利用率与OpenACC日志有证据。失败保持待验证，不回CPU、不中断现有普通CPU任务。
2. collect194795含interface完整raw；新GPU_resume_v1也加入后续归档，不导出POTCAR/WAVE许可资源。
3. 审计恢复后端点身份/力收敛，再扩展LiF、Li3N迁移路径。当前没有已完成NEB势垒标签。
4. 准备真正无真空全周期多相结构；补充界面/Ag化学/剪切DFT标签，单相E误差未过门槛前不生产多相MD最佳比例。
5. 当前引用核对可继续取得ref21 AgF2007全文、原作者原始脚本/结构，避免凭摘要解释负剪切。
6. 定期WebDAV保全新的原始计算、文献、代码、控制记录和报告；scripts/backup_checkpoint.ps1。HEAD字节核验+本地SHA，不宣称远端内容SHA复核。

## 基础操作

local .venv/Scripts/python.exe；主 ssh battery-server。V100 compute@<GPU_NODE_V100>，key $HOME/.ssh/id_ed25519_v100_cluster，项目<V100_SERVER_ROOT>/sei_inverse_design，runtime/v100_portable_v1_20261105/bin/python。P40 aiuser@<GPU_NODE_P40>，项目<P40_SERVER_ROOT>/sei_inverse_design，runtime/p40_CPU_portable_v1_20261105/bin/python（历史名称含CPU，但已验证cuda工作）。共享环境不修改。

历史完整记录在docs/CONTINUE_before_GPU_methods_20261105.md及docs/CONTINUE_history_20261104T221451Z.md；遇与本文件冲突，以用户最新授权为准。持续目标保持active。
