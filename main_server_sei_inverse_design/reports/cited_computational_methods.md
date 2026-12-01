# SEI 计算方法的引用追溯与实施约定

核对日期：2026-11-05。原始研究 DOI：10.1038/s41586-025-09675-8。这里只将已获取并读到的方法写成已知；未知参数不从另一篇文章静默补齐。公共上游软件源码并非原作者计算脚本。

## 原文与引用的关系

| 任务 | 文献与关系 | 已核对方法 | 本项目实施与证据范围 |
|---|---|---|---|
| 界面 DFT | 原文 SI，PDF p7 | VASP、PAW、文字明确 PBE、650 eV、电子收敛 1e-5 eV、力阈值 0.04 eV/Å | 保留原文基线；独立 k 点和截断能收敛后提高精度，所有差异列明 |
| 界面空位迁移 | 原文 SI 及其 ref7 CI-NEB、ref8 He2017 | Li 空位、阴离子可弛豫，额外电子及均匀补偿背景 | 原文具体 NELECT、图像数、弹簧常数未知；本项目明确记录 q=-1 等独立选择，不宣称逐输入复刻 |
| 扩散与电导率 | SI ref8：He, Zhu, Mo，Nat Commun 8,15893 (2017) | AIMD 非自旋、Γ 点、2 fs；100 K 初始化、2 ps 升温、NVT Nosé–Hoover；300–1500 K；100–600 ps 并检查扩散收敛；多时间起点 MSD 和 Nernst–Einstein 电导率，另分析协同迁移 | 这些温度/时长是引用文献的方法，并不是 Nature 原文全部明示的设置；原文界面 AIMD 是 700 K、50 ps。长时间与跨温度扩散统计需单独验证 |
| 二元纳米多晶力学 | 原文 SI PDF p72–73；refs51–53 Atomsk、ASE、SevenNet | 30 Å 立方盒、Voronoi、同一体对角线晶粒种子集、随机晶向；400 K NPT 50 ps；静态淬火至 0 K、fmax<0.01 eV/Å；小应变+离子弛豫拟合 Cij、VRH | 原始种子坐标/数量、随机种子、SevenNet 模型版本、应变网格未取得。原文三组 B/G 是此模型流程的结果，不是统一单晶 DFT 标签 |
| Ag2S 延展机制 | SI ref22：Li et al., npj Comput Mater 4,44 (2018)；正文及 SI 已获取 | VASP PBE/PAW、500 eV、EDIFF 1e-6 eV、力 0.01 eV/Å；96 原子；Γ 中心网格分辨率 2π/40 Å^-1；Ag 4d10 5s1、S 3s2 3p4。准静态剪切/拉伸每步约1%，弛豫其余五个应变分量，残余应力<0.1 GPa；另有压剪耦合 | 作为非线性变形/理想强度的直接引用方法。不能用 B/G 或小应变杨氏模量替代其断键重连和失效分析 |
| 统一单相 Cij / E | de Jong et al., Scientific Data 2,150009 (2015)，**补充相关方法，未确认是原文直接引用**；MP 官方文档 | 近零应力结构、六个独立 Green–Lagrange 应变分量、默认 ±0.5%/±1%，每点固定晶胞弛豫离子，24 应力点，比较应变范围；VRH 和机械稳定性检查 | 用于补全原文未披露的单相方法。模型零压响应与固定 DFT 晶胞的模型切线分开保存。本文的15%应变范围标准不等于本项目的模型精度准入 |

## 电导率输出的物理约定

固定体积、平衡后的 NVT 轨迹，先处理周期边界和整体漂移，按 Li 身份保持连续的未折返坐标。三维体系：

\[
D^*=\lim_{t\to\infty}\frac{1}{6tN}\left\langle\sum_i|\Delta r_i(t)|^2\right\rangle,
\qquad\mu_{NE}=\frac{qD^*}{k_BT},\qquad\sigma_{NE}=\frac{Nq^2D^*}{Vk_BT}.
\]

NE 电导率是忽略离子间位移交叉项的估计。补充计算 Li 子晶格集体位移：

\[
D_\sigma=\lim_{t\to\infty}\frac{1}{6Nt}\left\langle\left|\sum_i\Delta r_i(t)\right|^2\right\rangle,
\quad f=D_\sigma/D^*,\quad\sigma_{Li,coll}=\frac{Nq^2D_\sigma}{Vk_BT}.
\]

明确 f 的定义，避免与文献 Haven ratio 的倒数约定混淆。若阴离子或其他阳离子也迁移，完整总电导率须使用所有迁移物种的电荷加权集体位移及交叉项；Li 子晶格结果不直接叫总电解质电导率。界面/层状结构另报平行和垂直方向，真空盒总体积不能直接用于致密 SEI 体电导率。

N 是轨迹中指定 Li 离子数，不应同时再乘空位分数而重复计数。人工缺陷体系结果必须报告实际成分和缺陷浓度，不能替代平衡缺陷体系。AgF、Ag2S 无本征 Li，纯相 Ag 扩散不能冒充 Li 电导率。NEB 提供给定机制的势垒，推算绝对电导率还需载流子浓度、跃迁网络、前因子/相关效应。低温无足够跃迁时只报告统计不足，禁止由振动 MSD 斜率宣称可靠室温电导率。

## 力学输出的物理约定

应变 Voigt 顺序 xx,yy,zz,yz,xz,xy，剪切列采用工程剪应变；大于无穷小的有限应变采用 Green–Lagrange E 与第二 Piola 应力 S=det(F)F^-1 σ F^-T 保持功共轭。应力统一为拉伸为正，原始 VASP 压应力须记录符号转换。

由正定 Cij 计算 BV/BR/GV/GR，B=(BV+BR)/2，G=(GV+GR)/2；E=9BG/(3B+G)，ν=(3B−2G)/[2(3B+G)]。这里 E 是无织构多晶等效近似；有织构复合材料另需方向弹性。原文纳米多晶得到的等效 Cij 与单晶 Cij 的 VRH 来源分开。

B/G 只作为延展性代理；理想强度、塑性应变、滑移/解理竞争、裂纹扩展和断裂韧性分别验证。AgF 当前独立 PBE 小应变出现负 C44，不纳入可信 E 排名；HSE 是独立诊断，不能静默替换 PBE 数据。原文 SI ref21 的 AgF 声子软化文献列入待取得全文项，目前不能用未核对摘要解释具体差异。

## 缺失与引用不一致

1. 原文 SI 的 DFT 文字写 PBE，但其 ref4 是 Heyd–Scuseria (2004) HSE 相关论文。保留这一不一致，等待原始 INCAR 才能解决；不能据编号把基线改为 HSE。
2. 原作者原始 INCAR/KPOINTS/POSCAR、NEB 全套和多晶生成/MD 脚本仍未获得。公开 source data 表格与 SI 已归档。
3. 已取得 SevenNet 与 InterOptimus 公共源码的历史提交，均标注“出版截止日前的上游版本，并非证实原作者采用版本”。Atomsk 部分下载未成功，错误保留。
4. 直接 requests 得到的 PMC HTML 存在验证码页；仅下载成功不代表全文有效。He2017 改取出版商全文并核验内容，de Jong 通过网页读取和 MP 官方方法互核。保留无效下载状态，不计入全文已取得。

## 来源

- 原文 SI：https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09675-8/MediaObjects/41586_2025_9675_MOESM1_ESM.pdf
- He2017：https://pmc.ncbi.nlm.nih.gov/articles/PMC5482052/ 与 https://www.nature.com/articles/ncomms15893
- Li2018 作者存档（正文和 SI）：https://authors.library.caltech.edu/records/f3krj-sfg68
- de Jong2015：https://pmc.ncbi.nlm.nih.gov/articles/PMC4432655/
- MP 官方方法：https://docs.materialsproject.org/methodology/materials-methodology/elasticity
- SevenNet：https://github.com/MDIL-SNU/SevenNet
- Atomsk：https://atomsk.univ-lille.fr/doc/en/mode_polycrystal.html
- InterOptimus：https://github.com/HouGroup/InterOptimus

本文件是方法追溯与后续计算约定，未产生新的 DFT/电导率标签，也未确定最佳相或最佳比例。
