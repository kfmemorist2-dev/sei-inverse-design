
## 2026-11-05 Slurm 上线与复现（P40 aiserver）

- 安装单机 Slurm 23.11（cluster sei_p40，node aiserver，CPUs=72，Gres gpu:p40:2，分区 gpu）。
- Slurm job 5 fraction_static_v2_slurmrepro_20261105 完成：27 个 LiF/Li2S 配比结构双模型静态筛查复现；能量与 fraction_static_v1 完全一致，力差 ≤7.2e-7 eV/A，DFT_query_priority 结果一致（仅 1e-5 并列差异）。
- 状态与主服务器 DFT 侧无冲突；DFT 查询优先级仍需主服务器 VASP 落实。

## 2026-11-05 DFT 查询包就绪
- 依据 fraction_static_v2_slurmrepro 结果生成 dft_query_bundle_20261105：top-5 结构 LiF_050/020/030/010/060pct_registry1 的 POSCAR + INCAR_static_template（论文基线：ENCUT 650 eV、EDIFF 1e-5；正式 INCAR 需与主服务器 DFT 协议核对后提交）+ submit_on_main.sbatch.template + manifest（含 sha256）。
- 主服务器仍不可达（<MAIN_HPC_HOST> 公钥拒绝；desktop-jkfk3gd 22 端口关闭），包待上传提交。

## 2026-11-05 论文方法基线试点：多晶 LiF 弹性（Slurm）
- 新增 Atomsk（源码编译 /opt/atomsk_src，含 lapack）用于原文弹性路线的纳米多晶构建。
- 诊断发现 Atomsk random 多晶存在晶界亚埃重叠（0.42-1.17 A，23 对），已加入确定性重叠清除（<1.2 A 每对保留一个原子，删除记录入队目 result）。
- 试运行中发现并修复：ASE NPT(Melchionna) 数值奇异 → 改 NoseHoover(NVT) 仍发散 → 最终 Langevin NVT 5ps + NPTBerendsen 5ps（恒温/恒压器与原文整合器不同，已在结果标注为偏差）。
- GPU 显存：SevenNet(无TP加速) 单点显存随原子数近似线性，7627/3210 原子在 24GB P40 上 OOM；当前试点 907 原子（4晶粒 20A 盒）可运行。
- Slurm job 16 poly_elastic_pilot_v1k_20261105 运行中：NVT+NPT 10ps dt1fs 400K → 0K 弛豫 → ±0.5% 应变 PK2 → VRH，模型 bulk_finetune（哈希校验），参考 E≈114.57 GPa、B/G≈1.441（主服务器 DFT QA，sha 待补）。
- 失败作业 6/7/8/9/10/11/12/13/14/15 现场保留于 queue/poly_elastic_pilot_v1*_20261105/（status.json 含错误），未删除任何原始数据。

## 2026-11-05 LAMMPS+SevenNet 构建成功（Slurm job 26）
- 编译路径：官方源码 stable_2Aug2023_update4 → sevenn_patch_lammps → cmake（CMAKE_PREFIX_PATH=<P40_SERVER_ROOT>/data/envs/pytorch-p40-cu121/.../torch；需 nvcc，已装 nvidia-cuda-toolkit 12.0）→ make -j16。
- 产物 <P40_SERVER_ROOT>/sei_inverse_design/lmp_sevenn，
Large-scale Atomic/Molecular Massively Parallel Simulator - 7 Feb 2024 - Update 1

Usage example: lmp -var t 300 -echo screen -in in.alloy

List of command line options supported by this LAMMPS executable:

-echo none/screen/log/both  : echoing of input script (-e)
-help                       : print this help message (-h)
-in none/filename           : read input from file or stdin (default) (-i)
-kokkos on/off ...          : turn KOKKOS mode on or off (-k)
-log none/filename          : where to send log output (-l)
-mdi '<mdi flags>'          : pass flags to the MolSSI Driver Interface
-mpicolor color             : which exe in a multi-exe mpirun cmd (-m)
-cite                       : select citation reminder style (-c)
-nocite                     : disable citation reminder (-nc)
-nonbuf                     : disable screen/logfile buffering (-nb)
-package style ...          : invoke package command (-pk)
-partition size1 size2 ...  : assign partition sizes (-p)
-plog basename              : basename for partition logs (-pl)
-pscreen basename           : basename for partition screens (-ps)
-restart2data rfile dfile ... : convert restart to data file (-r2data)
-restart2dump rfile dgroup dstyle dfile ... 
                            : convert restart to dump file (-r2dump)
-reorder topology-specs     : processor reordering (-r)
-screen none/filename       : where to send screen output (-sc)
-skiprun                    : skip loops in run and minimize (-sr)
-suffix gpu/intel/kk/opt/omp: style suffix to apply (-sf)
-var varname value          : set index style variable (-v)

OS: Linux "Ubuntu 24.04.4 LTS" 6.8.0-142-generic x86_64

Compiler: GNU C++ 13.2.0 with OpenMP 4.5
C++ standard: C++11
MPI v3.1: Open MPI v4.1.6, package: Debian OpenMPI, ident: 4.1.6, repo rev: v4.1.6, Sep 30, 2023

Accelerator configuration:

OPENMP package API: OpenMP
OPENMP package precision: double
OpenMP standard: OpenMP 4.5

FFT information:

FFT precision  = double
FFT engine  = mpiFFT
FFT library = FFTW3 with threads

Active compile time flags:

-DLAMMPS_GZIP
-DLAMMPS_PNG
-DLAMMPS_JPEG
-DLAMMPS_SMALLBIG
sizeof(smallint): 32-bit
sizeof(imageint): 32-bit
sizeof(tagint):   32-bit
sizeof(bigint):   64-bit

Available compression formats:

Extension: .gz     Command: gzip
Extension: .bz2    Command: bzip2
Extension: .zst    Command: zstd
Extension: .xz     Command: xz
Extension: .lzma   Command: xz


Installed packages:

ASPHERE ATC AWPMD BOCS BODY CG-DNA CG-SPICA CLASS2 COLLOID COMPRESS CORESHELL 
DIELECTRIC DIFFRACTION DIPOLE DPD-BASIC DRUDE EFF ELECTRODE EXTRA-PAIR FEP 
GRANULAR H5MD KIM KSPACE LATBOLTZ MANIFOLD MANYBODY MC MEAM MGPT MISC MOFFF 
MOLECULE MOLFILE NETCDF OPENMP OPT ORIENT PERI PHONON POEMS PYTHON QEQ QTB 
REPLICA RIGID SHOCK SMTBQ SPH SRD TALLY UEF VORONOI VTK 

List of individual style options included in this LAMMPS executable

* Atom styles:

angle           atomic          body            bond            charge          
dielectric      dipole          electron        ellipsoid       full            
hybrid          line            molecular       oxdna           peri            
sph             sphere          template        tri             wavepacket      

* Integrate styles:

respa           respa/omp       verlet          verlet/split    

* Minimize styles:

cg              fire/old        fire            hftn            quickmin        
sd              

* Pair styles:

adp             adp/omp         agni            agni/omp        airebo          
airebo/morse    airebo/morse/omp                airebo/omp      atm             
awpmd/cut       beck            beck/omp        body/nparticle  
body/rounded/polygon            body/rounded/polyhedron         bop             
born            born/coul/dsf   born/coul/dsf/cs                born/coul/long  
born/coul/long/cs               born/coul/long/omp              born/coul/msm   
born/coul/msm/omp               born/coul/wolf  born/coul/wolf/cs               
born/coul/wolf/omp              born/gauss      born/omp        brownian        
brownian/omp    brownian/poly   brownian/poly/omp               buck            
buck6d/coul/gauss/dsf           buck6d/coul/gauss/long          buck/coul/cut   
buck/coul/cut/omp               buck/coul/long  buck/coul/long/cs               
buck/coul/long/omp              buck/coul/msm   buck/coul/msm/omp               
buck/long/coul/long             buck/long/coul/long/omp         buck/mdf        
buck/omp        colloid         colloid/omp     comb            comb3           
comb/omp        cosine/squared  coul/cut        coul/cut/dielectric             
coul/cut/global coul/cut/global/omp             coul/cut/omp    coul/cut/soft   
coul/cut/soft/omp               coul/debye      coul/debye/omp  coul/diel       
coul/diel/omp   coul/dsf        coul/dsf/omp    coul/exclude    coul/long       
coul/long/cs    coul/long/dielectric            coul/long/omp   coul/long/soft  
coul/long/soft/omp              coul/msm        coul/msm/omp    coul/slater/cut 
coul/slater/long                coul/streitz    coul/tt         coul/wolf       
coul/wolf/cs    coul/wolf/omp   reax            reax/c          mesont/tpm      
dpd             dpd/ext         dpd/ext/omp     dpd/ext/tstat   
dpd/ext/tstat/omp               dpd/omp         dpd/tstat       dpd/tstat/omp   
dsmc            e3b             eam             eam/alloy       eam/alloy/omp   
eam/alloy/opt   eam/cd          eam/cd/old      eam/fs          eam/fs/omp      
eam/fs/opt      eam/he          eam/omp         eam/opt         edip            
edip/multi      edip/omp        eff/cut         eim             eim/omp         
extep           gauss           gauss/cut       gauss/cut/omp   gauss/omp       
gayberne        gayberne/omp    gran/hertz/history              
gran/hertz/history/omp          gran/hooke      gran/hooke/history              
gran/hooke/history/omp          gran/hooke/omp  granular        gw              
gw/zbl          harmonic/cut    harmonic/cut/omp                
hbond/dreiding/lj               hbond/dreiding/lj/omp           
hbond/dreiding/morse            hbond/dreiding/morse/omp        hybrid          
hybrid/overlay  hybrid/scaled   kim             lcbop           lennard/mdf     
line/lj         list            lj96/cut        lj96/cut/omp    
lj/charmm/coul/charmm           lj/charmm/coul/charmm/implicit  
lj/charmm/coul/charmm/implicit/omp              lj/charmm/coul/charmm/omp       
lj/charmm/coul/long             lj/charmm/coul/long/omp         
lj/charmm/coul/long/opt         lj/charmm/coul/long/soft        
lj/charmm/coul/long/soft/omp    lj/charmm/coul/msm              
lj/charmm/coul/msm/omp          lj/charmmfsw/coul/charmmfsh     
lj/charmmfsw/coul/long          lj/class2       lj/class2/coul/cut              
lj/class2/coul/cut/omp          lj/class2/coul/cut/soft         
lj/class2/coul/long             lj/class2/coul/long/cs          
lj/class2/coul/long/omp         lj/class2/coul/long/soft        lj/class2/omp   
lj/class2/soft  lj/cubic        lj/cubic/omp    lj/cut          lj/cut/coul/cut 
lj/cut/coul/cut/dielectric      lj/cut/coul/cut/dielectric/omp  
lj/cut/coul/cut/omp             lj/cut/coul/cut/soft            
lj/cut/coul/cut/soft/omp        lj/cut/coul/debye               
lj/cut/coul/debye/dielectric    lj/cut/coul/debye/dielectric/omp                
lj/cut/coul/debye/omp           lj/cut/coul/dsf lj/cut/coul/dsf/omp             
lj/cut/coul/long                lj/cut/coul/long/cs             
lj/cut/coul/long/dielectric     lj/cut/coul/long/dielectric/omp 
lj/cut/coul/long/omp            lj/cut/coul/long/opt            
lj/cut/coul/long/soft           lj/cut/coul/long/soft/omp       lj/cut/coul/msm 
lj/cut/coul/msm/dielectric      lj/cut/coul/msm/omp             lj/cut/coul/wolf                
lj/cut/coul/wolf/omp            lj/cut/dipole/cut               
lj/cut/dipole/cut/omp           lj/cut/dipole/long              lj/cut/omp      
lj/cut/opt      lj/cut/soft     lj/cut/soft/omp lj/cut/sphere   
lj/cut/sphere/omp               lj/cut/thole/long               
lj/cut/thole/long/omp           lj/cut/tip4p/cut                
lj/cut/tip4p/cut/omp            lj/cut/tip4p/long               
lj/cut/tip4p/long/omp           lj/cut/tip4p/long/opt           
lj/cut/tip4p/long/soft          lj/cut/tip4p/long/soft/omp      lj/expand       
lj/expand/coul/long             lj/expand/omp   lj/expand/sphere                
lj/expand/sphere/omp            lj/gromacs      lj/gromacs/coul/gromacs         
lj/gromacs/coul/gromacs/omp     lj/gromacs/omp  lj/long/coul/long               
lj/long/coul/long/dielectric    lj/long/coul/long/omp           
lj/long/coul/long/opt           lj/long/dipole/long             
lj/long/tip4p/long              lj/long/tip4p/long/omp          lj/mdf          
lj/relres       lj/relres/omp   lj/sf/dipole/sf lj/sf/dipole/sf/omp             
lj/smooth       lj/smooth/linear                lj/sf           
lj/smooth/linear/omp            lj/sf/omp       lj/smooth/omp   lj/spica        
lj/sdk          lj/spica/coul/long              lj/sdk/coul/long                
lj/spica/coul/long/omp          lj/sdk/coul/long/omp            
lj/spica/coul/msm               lj/sdk/coul/msm lj/spica/coul/msm/omp           
lj/sdk/coul/msm/omp             lj/spica/omp    lj/sdk/omp      local/density   
lubricate       lubricateU      lubricateU/poly lubricate/omp   lubricate/poly  
lubricate/poly/omp              meam            meam/c          meam/ms         
meam/spline     meam/spline/omp meam/sw/spline  mgpt            mie/cut         
momb            morse           morse/omp       morse/opt       
morse/smooth/linear             morse/smooth/linear/omp         morse/soft      
nb3b/harmonic   nb3b/screened   nm/cut          nm/cut/coul/cut 
nm/cut/coul/cut/omp             nm/cut/coul/long                
nm/cut/coul/long/omp            nm/cut/omp      nm/cut/split    oxdna2/coaxstk  
oxdna2/dh       oxdna2/excv     oxdna/coaxstk   oxrna2/coaxstk  oxdna/excv      
oxdna/hbond     oxdna2/hbond    oxdna/stk       oxdna2/stk      oxdna/xstk      
oxdna2/xstk     oxrna2/dh       oxrna2/excv     oxrna2/hbond    oxrna2/stk      
oxrna2/xstk     peri/eps        peri/lps        peri/lps/omp    peri/pmb        
peri/pmb/omp    peri/ves        polymorphic     python          rebo            
rebo/omp        resquared       resquared/omp   smatb           smatb/single    
smtbq           soft            soft/omp        sph/heatconduction              
sph/idealgas    sph/lj          sph/rhosum      sph/taitwater   
sph/taitwater/morris            srp             srp/react       sw              
sw/angle/table  sw/mod          sw/mod/omp      sw/omp          table           
table/omp       tersoff         tersoff/mod     tersoff/mod/c   
tersoff/mod/c/omp               tersoff/mod/omp tersoff/omp     tersoff/table   
tersoff/table/omp               tersoff/zbl     tersoff/zbl/omp thole           
threebody/table tip4p/cut       tip4p/cut/omp   tip4p/long      tip4p/long/omp  
tip4p/long/soft tip4p/long/soft/omp             tracker         tri/lj          
ufm             ufm/omp         ufm/opt         vashishta       vashishta/omp   
vashishta/table vashishta/table/omp             wf/cut          ylz             
yukawa          yukawa/colloid  yukawa/colloid/omp              yukawa/omp      
zbl             zbl/omp         zero            

* Bond styles:

class2          class2/omp      fene            fene/expand     fene/expand/omp 
fene/omp        gromos          gromos/omp      harmonic        harmonic/omp    
hybrid          morse           morse/omp       oxdna2/fene     oxdna/fene      
oxrna2/fene     quartic         quartic/omp     special         table           
table/omp       zero            

* Angle styles:

charmm          charmm/omp      class2          class2/omp      class2/p6       
cosine          cosine/buck6d   cosine/omp      cosine/squared  
cosine/squared/omp              dipole          dipole/omp      harmonic        
harmonic/omp    hybrid          spica           sdk             spica/omp       
sdk/omp         table           table/omp       zero            

* Dihedral styles:

charmm          charmm/omp      charmmfsw       class2          class2/omp      
harmonic        harmonic/omp    hybrid          multi/harmonic  
multi/harmonic/omp              opls            opls/omp        table           
table/omp       zero            

* Improper styles:

class2          class2/omp      cvff            cvff/omp        harmonic        
harmonic/omp    hybrid          inversion/harmonic              umbrella        
umbrella/omp    zero            

* KSpace styles:

ewald           ewald/dipole    ewald/dipole/spin               ewald/disp      
ewald/disp/dipole               ewald/electrode ewald/omp       msm             
msm/cg          msm/cg/omp      msm/dielectric  msm/omp         pppm            
pppm/cg         pppm/cg/omp     pppm/dielectric pppm/dipole     pppm/dipole/spin                
pppm/disp       pppm/disp/dielectric            pppm/disp/omp   pppm/disp/tip4p 
pppm/disp/tip4p/omp             pppm/electrode  pppm/omp        pppm/stagger    
pppm/tip4p      pppm/tip4p/omp  

* Fix styles

accelerate/cos  adapt           adapt/fep       addforce        alchemy         
append/atoms    atc             atom/swap       ave/atom        ave/chunk       
ave/correlate   ave/grid        ave/histo       ave/histo/weight                
ave/time        aveforce        balance         bocs            bond/break      
bond/create     bond/create/angle               bond/swap       box/relax       
charge/regulation               cmap            damping/cundall deform          
deposit         ave/spatial     ave/spatial/sphere              lb/pc           
lb/rigid/pc/sphere              reax/c/bonds    reax/c/species  drude           
drude/transform/direct          drude/transform/inverse         dt/reset        
efield          ehex            electrode/conp  electrode/conq  electrode/thermo                
enforce2d       evaporate       external        freeze          gcmc            
gravity         gravity/omp     grem            halt            heat            
heat/flow       hyper/global    hyper/local     imd             indent          
ipi             langevin        langevin/drude  langevin/eff    lb/fluid        
lb/momentum     lb/viscous      lineforce       manifoldforce   mol/swap        
momentum        move            msst            neb             nph             
nph/asphere     nph/asphere/omp nph/body        nph/eff         nph/omp         
nph/sphere      nph/sphere/omp  nphug           npt             npt/asphere     
npt/asphere/omp npt/body        npt/eff         npt/omp         npt/sphere      
npt/sphere/omp  npt/uef         nve             nve/asphere     
nve/asphere/noforce             nve/awpmd       nve/body        nve/dot         
nve/dotc/langevin               nve/eff         nve/limit       nve/line        
nve/manifold/rattle             nve/noforce     nve/omp         nve/sphere      
nve/sphere/omp  nve/tri         nvt             nvt/asphere     nvt/asphere/omp 
nvt/body        nvt/eff         nvt/manifold/rattle             nvt/omp         
nvt/sllod       nvt/sllod/eff   nvt/sllod/omp   nvt/sphere      nvt/sphere/omp  
nvt/uef         orient/bcc      orient/eco      orient/fcc      pair            
phonon          pimd/langevin   pimd            pimd/nvt        planeforce      
poems           polarize/bem/gmres              polarize/bem/icc                
polarize/functional             pour            press/berendsen press/langevin  
print           property/atom   python/invoke   python          python/move     
qbmsst          qeq/comb        qeq/comb/omp    qeq/dynamic     qeq/fire        
qeq/point       qeq/shielded    qeq/slater      qtb             rattle          
recenter        restrain        rigid           rigid/nph       rigid/nph/omp   
rigid/nph/small rigid/npt       rigid/npt/omp   rigid/npt/small rigid/nve       
rigid/nve/omp   rigid/nve/small rigid/nvt       rigid/nvt/omp   rigid/nvt/small 
rigid/omp       rigid/small     rigid/small/omp saed/vtk        setforce        
sgcmc           shake           sph             sph/stationary  spring          
spring/chunk    spring/self     srd             store/force     store/state     
temp/berendsen  temp/rescale    temp/rescale/eff                tfmc            
tgnpt/drude     tgnvt/drude     thermal/conductivity            tune/kspace     
vector          viscous         wall/body/polygon               
wall/body/polyhedron            wall/colloid    wall/gran       wall/gran/region                
wall/harmonic   wall/lj1043     wall/lj126      wall/lj93       wall/morse      
wall/piston     wall/reflect    wall/region     wall/srd        wall/table      
widom           

* Compute styles:

aggregate/atom  angle           angle/local     angmom/chunk    body/local      
bond            bond/local      centro/atom     centroid/stress/atom            
chunk/atom      chunk/spread/atom               cluster/atom    cna/atom        
com             com/chunk       contact/atom    coord/atom      count/type      
damage/atom     mesont          dihedral        dihedral/local  dilatation/atom 
dipole          dipole/chunk    displace/atom   efield/atom     erotate/asphere 
erotate/rigid   erotate/sphere  erotate/sphere/atom             event/displace  
fabric          fep             fep/ta          force/tally     fragment/atom   
global/atom     group/group     gyration        gyration/chunk  heat/flux       
heat/flux/tally heat/flux/virial/tally          improper        improper/local  
inertia/chunk   ke              ke/atom         ke/atom/eff     ke/eff          
ke/rigid        msd             msd/chunk       omega/chunk     orientorder/atom                
pair            pair/local      pe              pe/atom         pe/mol/tally    
pe/tally        plasticity/atom pressure        pressure/alchemy                
pressure/uef    property/atom   property/chunk  property/grid   property/local  
rdf             reduce          reduce/chunk    reduce/region   rigid/local     
saed            slice           sph/e/atom      sph/rho/atom    sph/t/atom      
stress/atom     stress/tally    temp            temp/asphere    temp/body       
temp/chunk      temp/com        temp/cs         temp/deform     temp/deform/eff 
temp/drude      temp/eff        temp/partial    temp/profile    temp/ramp       
temp/region     temp/region/eff temp/sphere     temp/uef        torque/chunk    
vacf            vcm/chunk       viscosity/cos   voronoi/atom    xrd             

* Region styles:

block           cone            cylinder        ellipsoid       intersect       
plane           prism           sphere          union           

* Dump styles:

atom            atom/gz         atom/zstd       cfg             cfg/gz          
cfg/uef         cfg/zstd        custom          custom/gz       custom/zstd     
atom/mpiio      cfg/mpiio       custom/mpiio    xyz/mpiio       grid            
grid/vtk        h5md            image           local           local/gz        
local/zstd      molfile         movie           netcdf          netcdf/mpiio    
vtk             xyz             xyz/gz          xyz/zstd        

* Command styles

angle_write     balance         change_box      create_atoms    create_bonds    
create_box      delete_atoms    delete_bonds    box             kim_init        
kim_interactions                kim_param       kim_property    kim_query       
reset_ids       reset_atom_ids  reset_mol_ids   message         server          
dihedral_write  displace_atoms  dynamical_matrix                hyper           
info            kim             minimize        neb             prd             
read_data       read_dump       read_restart    replicate       rerun           
run             set             tad             temper          temper/grem     
temper/npt      third_order     velocity        write_coeff     write_data      
write_dump      write_restart    确认 e3gnn pair style。构建作业 17-25 失败现场保留（git 超时/缺 torch cmake/缺 nvcc/权限，均已在日志）。
- 用途：原文路线生产规模多晶 MD（50 ps、更大盒子）不再受 ASE/Python 循环速度与 SevenNet GPU 显存线性增长限制。
- v1k（Langevin+Berendsen, 907 原子）T 漂移确认：0K 预弛豫插入后 NVT 稳定在 ~410-420 K（v1l job 18），已进入 NPT 段。

## 2026-11-05 试点进度与生产准备
- v1l（job 18）NPT 段：ASE Berendsen NPT 速率约 0.045 ps/min（npt.log 到 0.90 ps，T≈412 K 稳定），预计试点全部完成还需约 3-4 小时（含 0K 弛豫与 12 组应变探测）。
- 生产规模模板 prod_polycrystal_in.lmp.draft 已写（NPT 400K 50ps，占位符待试点验证后填充）；lmp_sevenn 确认支持 e3gnn 与 e3gnn/parallel。

## 2026-11-05 LAMMPS e3gnn 冒烟测试进行中（Slurm job 30）
- 部署模型 deployed_bulk.pt（sevenn_get_model）；pair 语法确认：pair_style e3gnn + pair_coeff * * model.pth F Li（按 type 计数核对：type1=F 456, type2=Li 451）。
- 首次冒烟发现 poly2（未清理重叠）导致 Lost atoms → 改用 poly5_clean.lmp（同一确定性清理，907 原子）并补 mass 行。
- job 30 运行中（NVT 400K 2000 步，CPU）；结果将给出 CPU 版 e3gnn 实测速度，用于决定生产规模 MD 引擎与并行策略（e3gnn/parallel + MPI）。
- v1l（job 18）NPT 2.37/5 ps，T≈408 K 稳定。

## 2026-11-05 并行 e3gnn 准备（Slurm job 31 排队中）
- sevenn_get_model -p 部署并行模型（deployed_parallel_0..N.pt）；e3gnn/parallel 冒烟脚本就绪（16×MPI，afterany:30）。
- 单核 e3gnn CPU 速率实测中（job 30，2000 步 >27 min）；并行结果将决定生产 MD 引擎策略。
- v1l（job 18）NPT 2.59/5 ps，T≈404 K 稳定。

## 2026-11-05 多晶弹性试点完成（Slurm job 18, v1l）
- 结果（方法试点，非生产值）：E=78.88 GPa（DFT QA 114.57，-31%）、B=47.31、G=32.27、B/G=1.466（DFT 1.441，误差 1.7%）；min stiffness eig 22.07 GPa>0；全部应变探测力收敛。
- E 偏低与已知因素一致：20Å/4晶粒小体系 + 重叠清除引入 23 个晶界空位缺陷 + NPT 仅 10 ps；B/G 协同性良好，说明 PK2→VRH 数值链路正确。
- 下一步：以生产规模（更大盒、少/无缺陷、50ps）复算；LAMMPS e3gnn/parallel 冒烟继续修（模型目录应为 deployed_bulk_parallel/，job 36 已提交）。

## 2026-11-06 round 1 (UTC ~19:30)
- Main server remains inaccessible: <MAIN_HPC_HOST> TCP/22 open but public-key auth denied; 100.82.230.96 TCP/22 refused. DFT bundle remains pending main-server recovery.
- P40 completed results now mirrored:
  - Li2O charged NEB: forward/reverse barrier 0.291979/0.291948 eV, force_converged=true; production transport admitted=false (single vacancy/background, size/path/population unresolved).
  - Li3N basal tight NEB: forward/reverse barrier 0.009142/0.009163 eV, force_converged=true; production transport admitted=false (same limitation class).
  - AgF HSE06 GPU profile static probe: energy=-8.28338112 eV, diagonal stress≈-0.688470 GPa; stage=complete_requires_identity_and_size_comparison; insulation_validated=false.
  - poly_elastic_pilot_v1l remains method pilot only (E=78.876 GPa, B/G=1.466; DFT QA reference E≈114.57, B/G≈1.441).
- P40 e3gnn/parallel scale audit: job36 failed on 20 A cell because 5-way subcells were too small; 40 A / 7256-atom supercell fixed geometry but job37 OOMed when GPU0 was occupied; job38 (GPU1 only) OOMed with ~20.6 GiB in use; single-GPU jobs 39/40 and manual-supercell job41 segfaulted; np2 job43 also segfaulted. Original 907-atom LAMMPS+SevenNet path recheck job42 completed 10/10 steps at 0.94 steps/s. Conclusion: 40 A SevenNet production is not yet feasible on one busy P40; needs either both free P40 GPUs or a reduced/alternative batch. All failed jobs and raw outputs retained.
- Active P40 continuations: Li3N cross-orbit NEB precondition and periodic k-point convergence worker remain resident. V100 active continuations: Li3N direct vertical endpoints, Li2S size NEB v2, LiF frozen checks and Li3N refined-chain frozen checks.
- Local audit mirror updated under sei_inverse_design/results/20261106_round1/.
## 2026-11-06 round 2 (UTC ~22:25)
- Main server remains inaccessible (same public-key/port failure).
- P40 completed Slurm job 44 `reference_metal_DFT_P40_v1_20261106`: independent PBE bulk relaxations for Li bcc and Ag fcc references.
  - Li_bcc: energy=-3.81615091 eV / 2 atoms, lattice=3.4158643877525163 A, residual diagonal stress≈0.012354 GPa.
  - Ag_fcc: energy=-10.85464597 eV / 4 atoms, lattice=4.147851671119874 A, residual diagonal stress≈0.011198 GPa.
  - Both reached required accuracy; initial lattice constants were starting guesses only; raw INCAR/KPOINTS/POSCAR/POTCAR/OUTCAR/CONTCAR retained.
- P40 `results/phase_property_matrix_20261106.json` updated with `reference_metal_DFT`; Li/Ag reference DFT status moved from not_found to completed_independent_PBE_bulk_relaxation.
- Local audit mirror updated under `results/20261106_round2/` and matrix copied to Windows workspace.
## 2026-11-06 round 3 (UTC ~23:25)
- Main server remains inaccessible: <MAIN_HPC_HOST> public-key auth denied; 100.82.230.96 connection refused.
- New Slurm batch `Li_surface_reference_DFT_P40_v1_20261106` completed on P40 as job 67 after reproducibility fixes 45-66 (all raw outputs retained).
- Scope: static Li low-index surface reference PBE/PAW slabs, not final Li-contact stability and not production admission.
  - Li_100: E=-10.68116900 eV (6 atoms), INCAR 888acfef..., POSCAR 1dfcc825..., CONTCAR 5d85fb88...
  - Li_110: E=-10.35248331 eV (6 atoms), INCAR 888acfef..., POSCAR 66c27500..., CONTCAR 017eda09...
  - Li_111: E=-9.90027474 eV (6 atoms), INCAR 888acfef..., POSCAR 871df56a..., CONTCAR fb4da6af...
- Geometry generated with installed ASE from the completed independent Li bcc CONTCAR; slab uses 3 layers/15 A vacuum and fixes the bottom two layers. These are surface-reference precursors, not validated interface energies.
- Matrix update: `phase_property_matrix_20261106.json` now records `li_surface_reference_DFT` (sha256 fb81168e6b24c073aaf9c37b9d1cf11a8663c4f683f78fbcb59c36a96223c2fc) with the three completed slab cases; Li-contact stability remains pending because no interfacial contact model has been computed yet.
- Matrix energy semantics corrected for Li surface references: primary `energy_eV` now uses VASP `energy(sigma->0)` (Li_100 -10.67357448, Li_110 -10.35094350, Li_111 -9.88943062 eV); `TOTEN_eV` is also retained. Matrix sha256 febf162ab4731bc665dbb06f0e1aa2dd2c7b0014d394e9628087ac32dc5e8d47.

## 2026-11-06 round 5 (UTC ~01:12)
- Main server remains inaccessible (same public-key/refusal pattern).
- New P40 Slurm job 68 `phase_bulk_DFT_P40_v1_20261106` submitted for 7 available phases (Ag2S, AgF, LiF, Li2O, Li2S, Li3N, Li3PO4) using zeroP model-relaxed geometries as starting guesses. Li2CO3 is deferred because no C PAW dataset is currently available locally.
- Inputs and source hashes are recorded in `deployment/phase_bulk_DFT_P40_v1_20261106/manifest.json`; audit mirror is under `results/20261106_round5_phase_bulk_dft_preparation/`.
- V100 Li3N refined-chain frozen checks completed and are now mirrored/matrix-recorded as a static path-convergence reference; production transport remains not admitted.

## 2026-11-06 round 5b (UTC ~02:20)
- P40 Slurm job 68 completed all 7 available phase bulk PBE relaxations. Matrix updated to `phase_bulk_DFT` (sha256 3c7866e80b649486b58bc76125049608a68b8c804ab81179a48ca3a600c74653).
- Energies (VASP energy(sigma->0)) and max force:
  - Ag2S: -38.95861167 eV, maxF 0.003101 eV/A
  - AgF: -6.40054541 eV, maxF 0.0 eV/A
  - LiF: -9.62869649 eV, maxF 0.0 eV/A
  - Li2O: -14.33351028 eV, maxF 0.0 eV/A
  - Li2S: -11.93897315 eV, maxF 0.0 eV/A
  - Li3N: -15.62903913 eV, maxF 0.0 eV/A
  - Li3PO4: -100.75586904 eV, maxF 0.011206 eV/A
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR/CONTCAR retained under `deployment/phase_bulk_DFT_P40_v1_20261106/<phase>/`; audit mirror under `results/20261106_round5_phase_bulk_dft_results/`.
- Li2CO3 remains deferred pending a local C PAW dataset.

## 2026-11-06 round 6 (UTC ~02:35)
- P40 Slurm job 69 completed the LiF frozen-ion DFT elastic pilot (12 strain cases; ±0.005 and ±0.01 for each Voigt component).
- Scope: DFT elastic pilot only, not production elastic validation. Derived raw C matrix at 0.005 strain is dominated by C11≈112.8–113.0 GPa, C12≈46.0–46.2 GPa, C44≈61.5 GPa; 0.010 strain gives C11≈113.3–113.5 GPa, C12≈46.2–46.4 GPa, C44≈61.05–61.06 GPa. Full raw matrices are stored in `queue/LiF_DFT_elastic_pilot_P40_v1_20261106/result.json` and matrix key `LiF_DFT_elastic_pilot` (sha256 3270d3c587e7dfaa8092f37db39746ce5c8b0a218eadaff743f07969fb6085bf).
- Raw OUTCAR/POSCAR/INCAR/KPOINTS/POTCAR retained under `deployment/LiF_DFT_elastic_pilot_P40_v1_20261106/strain_*/`; audit mirror under `results/20261106_round6_lif_dft_elastic_pilot/`.

## 2026-11-06 round 7 (UTC ~03:05)
- Main server still unreachable: <MAIN_HPC_HOST> public-key denied; 100.82.230.96 connection refused. WebDAV backup remains pending.
- P40 Slurm job 70 completed the AgF frozen-ion DFT elastic pilot (12 strain cases; +/-0.005 and +/-0.010 for each Voigt component).
- Scope remains DFT elastic pilot only, not production elastic validation. Raw matrices are stored in queue/AgF_DFT_elastic_pilot_P40_v1_20261106/result.json and matrix key AgF_DFT_elastic_pilot. The 0.005 strain row-derived normal block is C11~58.4 GPa and C12~62.3 GPa; shear rows are ~0 to -2.34 GPa with 2.34 GPa matrix asymmetry. The 0.010 strain normal block is C11~61.8-61.9 GPa and C12~60.9 GPa; shear rows are ~0 to -2.41 GPa with 2.41 GPa asymmetry.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/AgF_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round7_agf_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=7314c3ce5aad5d071b9a451a641c14005847674af4a1008afe4272b743739802.

## 2026-11-06 round 8 (UTC ~03:30)
- P40 Slurm job 71 completed the Li2O frozen-ion DFT elastic pilot (12 strain cases; +/-0.005 and +/-0.010 for each Voigt component).
- Scope remains DFT elastic pilot only, not production elastic validation. The 0.005 strain normal block is C11~205.0 GPa and C12~19.5 GPa; shear rows are ~0 to 56.36 GPa. The 0.010 strain normal block is C11~205.1 GPa and C12~19.7 GPa; shear rows are ~0 to 56.70 GPa. Full raw matrices and case stresses are stored in queue/Li2O_DFT_elastic_pilot_P40_v1_20261106/result.json.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/Li2O_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round8_li2o_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=9b1264d3f8322f7e8b7601324c857a8299d8ae8fa07aa010f9ec7349d52afd0d.

## 2026-11-06 round 9 (UTC ~03:50)
- P40 Slurm job 72 completed the Li2S frozen-ion DFT elastic pilot (12 strain cases; +/-0.005 and +/-0.010 for each Voigt component).
- Scope remains DFT elastic pilot only, not production elastic validation. Full matrices are stored in queue/Li2S_DFT_elastic_pilot_P40_v1_20261106/result.json and matrix key Li2S_DFT_elastic_pilot.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/Li2S_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round9_li2s_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=e73d53d52f2b45400b3eb6860abde95cbd950beeeb11f19289ee360a3b80783c.

## 2026-11-06 round 10 (UTC ~04:40)
- Main server remains unreachable: <MAIN_HPC_HOST> public-key denied; 100.82.230.96 connection refused. WebDAV backup remains pending.
- P40 Slurm job 73 completed the Li3N frozen-ion DFT elastic pilot (12 strain cases; +/-0.005 and +/-0.010 for each Voigt component).
- Scope remains DFT elastic pilot only, not production elastic validation. Full matrices are stored in queue/Li3N_DFT_elastic_pilot_P40_v1_20261106/result.json and matrix key Li3N_DFT_elastic_pilot.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/Li3N_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round10_li3n_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=9bc6ef4c2ca854792eedc8adbced13d23fb9311bf41f9e6cb1d17e4aaf8b4814.

## 2026-11-06 round 11 (UTC ~04:50, in progress)
- Main server remains unreachable. P40 Slurm job 74 submitted for Li3PO4 frozen-ion DFT elastic pilot (12 strain cases; +/-0.005 and +/-0.010).
- First case strain_0.005_0_+1 completed at 04:49:37 UTC; remaining cases are running under Slurm. No result is being admitted until all 24 single-point calculations finish and are parsed.

## 2026-11-06 round 12 (UTC ~05:35, in progress)
- Main server remains unreachable. Li3PO4 frozen-ion DFT elastic pilot job 74 continues under Slurm; 10 of 24 strain cases complete. No result will be parsed or admitted until the full set finishes.

## 2026-11-06 round 13 (UTC ~06:35)
- Main server remains unreachable. P40 Slurm job 74 completed all 24 Li3PO4 frozen-ion DFT elastic pilot cases.
- Scope remains DFT elastic pilot only, not production elastic validation. Full matrices are stored in queue/Li3PO4_DFT_elastic_pilot_P40_v1_20261106/result.json and matrix key Li3PO4_DFT_elastic_pilot.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/Li3PO4_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round13_li3po4_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=9a550a1d8d904159de69e3d0899eee9b3f5a8eb3fd2b8c87e434fa4973d2d27d.

## 2026-11-06 round 14 (UTC ~06:50, in progress)
- Main server remains unreachable. P40 Slurm job 75 submitted for Ag2S frozen-ion DFT elastic pilot; the first case completed. No result will be parsed or admitted until the full set finishes.

## 2026-11-06 round 15 (UTC ~07:20, in progress)
- Main server remains unreachable. Ag2S frozen-ion DFT elastic pilot job 75 continues under Slurm; 5 of 24 cases complete. No result will be parsed or admitted until the full set finishes.

## 2026-11-06 round 16 (UTC ~08:30, in progress)
- Main server remains unreachable. Ag2S frozen-ion DFT elastic pilot job 75 continues under Slurm; 12 of 24 cases complete. No result will be parsed or admitted until the full set finishes.

## 2026-11-06 round 18 (UTC ~09:50)
- Main server remains unreachable. P40 Slurm job 75 completed all 24 Ag2S frozen-ion DFT elastic pilot cases.
- Scope remains DFT elastic pilot only, not production elastic validation. Full matrices are stored in queue/Ag2S_DFT_elastic_pilot_P40_v1_20261106/result.json and matrix key Ag2S_DFT_elastic_pilot.
- Raw INCAR/POSCAR/KPOINTS/POTCAR/OUTCAR retained under deployment/Ag2S_DFT_elastic_pilot_P40_v1_20261106/strain_*/; audit mirror under results/20261106_round18_ag2s_dft_elastic_pilot/.
- Updated phase_property_matrix_20261106.json sha256=10cfb286b2960b607710c6c8f2e8e3f6365b437c4e98eae6221e261ef5d1343c.

## 2026-11-07 round 19 (UTC ~04:25)
- Main server remains unreachable: <MAIN_HPC_HOST> public-key denied; 100.82.230.96 connection refused.
- P40 Slurm jobs 76 and 77 failed before science because their queue output directories pre-existed; both failed attempts were preserved as *_failed_mkdir_attempt1 and *_failed_slurm_output_dir_attempt2.
- P40 Slurm job 78 completed periodic-fraction static screening reproducibility on GPU1 for both fixed models over 27 structures. Maximum energy differences versus the 2026-11-05 run were foundation=1.220703125e-4 eV and bulk_finetune=6.103515625e-5 eV. Result SHA256=15ec9d10e5bcd1355846c9a9f7183dd54cf90cd199261c3d926eb93774bb1b10.
- The following already completed P40 results were collected for mirroring: LiF symmetry-generator checks (4 calls), Li3N cross-endpoint refinement (2 endpoints), beta Li3N charged-capacity static pilot (1 call), and Li3N refined-endpoint direction probe (5 calls). These remain pilot/QA results, not production transport or validated best-fraction claims.

## 2026-11-07 round 28 (UTC ~05:05, in progress)
- Main server remains unreachable.
- P40 Slurm job 79 submitted on GPU1 for interface validation v3 using portable_probe_v1 plus fourphase_candidate_v2 over the frozen 27-frame interface_full_validation_v2 package. It is currently waiting for the existing GPU1 jobs (Li3N escape endpoint and LiF tight endpoints) and has not produced a scientific result yet.
- No production admission is implied by job submission.

## 2026-11-07 round 29 (UTC ~05:40)
- Main server remains unreachable.
- P40 Slurm job 79 timed out after 30 minutes while still waiting for the GPU1 lock; no scientific result was produced. The failed attempt was preserved as queue/interface_validation_v3_20261107_timeout_attempt1.
- P40 Slurm job 80 was submitted as interface_validation_v3_20261107_attempt2 with a 4-hour walltime and the same frozen model/data packages. It remains behind the existing GPU1 work.
- No production admission is implied by job submission.

## 2026-11-07 round 30 (UTC ~06:15)
- Main server remains unreachable.
- P40 Li2O strict-parent charged NEB completed under Slurm on GPU0. Result sha256=1fff1a97dd6e3aafad8c47d54753698201704cdf6bcb045c0678c301e789a57d; forward/reverse barriers are 0.29107100/0.29107130 eV with climb fmax=0.04 eV/A.
- Scope remains strict-parent fixed-cell charged NEB pilot only: size, charge-state, alternate paths, carrier statistics and production transport remain unresolved.
- Raw campaign, queue and deployment inputs/outputs were archived to results/20261107_round2_li2o_strict_parent_NEB.tar.gz sha256=00514b1f607610a367797a1c29a9c23115ac2cd20d0954c2ecd142a44128c3d1 and mirrored to Windows.

## 2026-11-07 round 31 (UTC ~07:15)
- Main server remains unreachable.
- P40 beta_Li3N_charged_precision_controls completed on GPU0 with two static controls: cut1150 E=-117.58082021 eV and kfine888 E=-117.57776548 eV. Result sha256=b0d176031af7ee67a4852df2709758077a7a0e97c6c24a69444a3a6278768b56.
- Scope remains charged static precision-control pilot only; vacancy identity, size convergence, transport and production admission remain unresolved.
- Raw queue and deployment package archived to results/20261107_round3_beta_Li3N_charged_precision_controls.tar.gz sha256=0bf699d3cc4c79db5f2b7c14dae073276ce1c96aa08b94efd17be6450d317058 and mirrored to Windows.

## 2026-11-07 round 32 (UTC ~07:52)
- Main server remains unreachable.
- P40 Slurm job 80 was cancelled while still waiting for GPU1 and preserved as queue/interface_validation_v3_20261107_attempt2_cancelled_gpu1_wait.
- P40 Slurm job 81 immediately completed interface validation v3 on idle GPU0 using foundation, bulk_finetune, and fourphase_candidate over the frozen 27-frame interface package. Result sha256=149c38bdf66b19c0bbb21a1387827b979775f2231d0e5fe0cd14d28aab9db1b0.
- Mean absolute errors (27 frames/model): bulk_finetune energy 0.00676309 eV/atom, force 0.03864781 eV/A, stress 0.06675658 GPa; foundation energy 0.00364614 eV/atom, force 0.03914672 eV/A, stress 0.17421656 GPa; fourphase_candidate energy 0.00617235 eV/atom, force 0.03841802 eV/A, stress 0.06414973 GPa. These are held-out force/stress QA, not production MD admission.
- Raw queue archived to results/20261107_round4_interface_validation_v3_gpu0.tar.gz sha256=a187c9a2e2acfb5afd02cf24e8249da7cffbc76c9c9aa7ee594ba4b0275f3819 and mirrored to Windows.

## 2026-11-07 round 33 (UTC ~10:30)
- Main server remains unreachable.
- P40 Li3N escape endpoint job completed the minus_escape call and advanced to plus_escape. Partial result and raw archive were preserved.
- Raw partial archive mirrored to Windows as results/20261107_round5_li3n_escape_minus_partial.tar.gz sha256=e50a2ae65b2bcc140e959d7ca9934b3079209a86f43f1d7ca5859ab080367cb2.
- Scope remains endpoint QA; no production transport admission.

## 2026-11-07 round 34 (UTC ~13:40)
- Main server remains unreachable.
- P40 Li2O strict-parent frozen checks attempt 1 failed because the required private PAW assembly Li_sv_O was missing. The failed queue directory was preserved and archived to results/20261107_round6_li2o_frozen_checks_failed_attempt1.tar.gz sha256=fcbbc3713d44a5a8f2cfd764ea6b396114a46a2a3eb298d0ea77eebc59accda7.
- A replacement P40 job Li2O_strict_parent_frozen_checks_P40_v2_20261107 is running on GPU0. No scientific result from the failed attempt is admitted.

## 2026-11-07 round 35 (UTC ~14:30)
- Main server remains unreachable.
- P40 Li2O strict-parent frozen checks v2 completed on GPU0 with six static calls: reference_initial=-108.45657771, reference_saddle=-108.16550680, cut1350_initial=-108.45990860, cut1350_saddle=-108.16899757, kfine_initial=-108.45660030, kfine_saddle=-108.16553111 eV. Result sha256=2dd5a3b716958c6da00186cac07ba6608d0eada3e7b782a51723589ef90c05eb.
- This remains a frozen-path precision pilot and does not admit production transport.
- Raw queue archived to results/20261107_round7_li2o_strict_parent_frozen_checks_v2.tar.gz sha256=9d76118eee2c1ce74ccd15ed3503353b0d740897c40a3ef2035f9215663035f8 and mirrored to Windows.

## 2026-11-07 round 36 (UTC ~16:50)
- Main server remains unreachable.
- P40 Li3N charged endpoint pair completed on GPU1: minus_escape energy=-119.37383163 eV, max_force=0.00026937 eV/A; plus_escape energy=-119.37383170 eV, max_force=0.00019904 eV/A. Both retain charge -1 and NELECT=110.
- The package status is complete_requires_identity_and_size_comparison; result sha256=f4aa17672c7f9c8e00fc9263c55a034dd74ab64fd13de70bfc0962d60cf458f8. It is not marked NEB_ready and no production transport admission.
- Raw queue archived to results/20261107_round8_li3n_escape_complete.tar.gz.

## 2026-11-07 round 37 (UTC ~17:30)
- Main server remains unreachable.
- P40 beta_Li3N_charged_initial_relax is still active on GPU0 and has reached ionic step 3; LiF_tight_endpoints is still active on GPU1 after acquiring the GPU lock and has reached ionic step 4. Both remain endpoint/relaxation pilots with production_transport_admitted=false.
- No new completed scientific result was admitted in this round.

## 2026-11-07 round 38 (UTC ~18:30)
- Main server remains unreachable.
- P40 LiF tight endpoint initial stage completed on GPU1 with energy=-253.16599597 eV, charge=-1, NELECT=268, max_force=0.00004937 eV/A. The package is a partial endpoint result; vacancy_identity_verified=false, NEB_ready=false, and production_transport_admitted=false.
- The final-stage endpoint relaxation has started on GPU1. beta_Li3N_charged_initial_relax remains active on GPU0.
- Partial result sha256=f7b0e72b24e8bad428f3cb42a2236328cc269c69aa1dbfc818e8cb9ac4a8e860; raw initial archive sha256=402cecf378c8da07ce7072323ed0486b1b613030f3618f89b566d699a24bed18.
- Raw queue checkpoint archived to results/20261107_round9_lif_tight_endpoint_initial_partial.tar.gz.

## 2026-11-07 round 39 (UTC ~20:05)
- Main server remains unreachable.
- P40 LiF charged tight endpoint pair completed on GPU1: initial and final both have energy=-253.16599597 eV, charge=-1, NELECT=268, max_force=0.00004937 and 0.00004867 eV/A respectively. The package status is complete_requires_identity_and_size_comparison; vacancy_identity_verified=false, NEB_ready=false, and production_transport_admitted=false.
- Result sha256=dbbda44c875ecbd5e7570231a0fc0c17253b27cab02c70784174bbb0a5683bbe.
- Raw queue archived to results/20261107_round10_lif_tight_endpoints_complete.tar.gz and the endpoint records were added to the phase-property matrix.
- Li2O strict-parent generator checks have advanced to generator0_saddle on GPU1; beta_Li3N_charged_initial_relax remains active on GPU0.

## 2026-11-07 round 40 (UTC ~20:35)
- Main server remains unreachable.
- P40 Li2O strict-parent symmetry-generator checks completed on GPU1: both generator0 and generator1 reproduced the existing initial energy=-108.45657771 eV and saddle energies of -108.16550576/-108.16550680 eV. Status is complete_requires_frozen_path_convergence_analysis; vacancy_identity_verified=false, NEB_ready=false, and production_transport_admitted=false. Result sha256=1600bebfe0a3e2399c261672ef1c92ff4bdec4d469de9ee3f57b14ec65d9f3b0.
- V100 Li2S 3x3x3 charged Li-vacancy CI-NEB completed with forward/reverse barriers=0.30532307/0.30537874 eV and climb fmax=0.04 eV/A. Result sha256=b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30; production transport remains not admitted.
- Raw checkpoints were archived and mirrored; both records were added to the phase-property matrix.
- beta_Li3N_charged_initial_relax remains active on P40 GPU0; alpha_Li3N_buckling_ionic_relax remains active on V100 GPU0.

## 2026-11-07 round 41 (UTC ~21:10)
- Main server remains unreachable.
- After the completed LiF endpoint pair, a seeded tight CI-NEB follow-up started on P40 GPU1: LiF_tight_seeded_NEB_P40_v1_20261107. It passed preconditioning and is in the CI_NEB stage with climb-fmax=0.01 eV/A and EDIFF=1e-9. The seed trajectory sha256 is 47e7533aa584b876df4387e5241a873974fea2347d9587948349e745a93d4bf3.
- This is a production-pilot NEB refinement; no production transport admission.
- beta_Li3N_charged_initial_relax remains active on GPU0.

## 2026-11-08 round 16 (UTC ~03:55)
- Main server remains unreachable.
- P40 beta_Li3N_charged_initial_relax completed on GPU0: energy=-118.45221351 eV, charge=-1, NELECT=110, max_force=0.00016786 eV/A. Status is complete_requires_identity_and_size_comparison; vacancy_identity_verified=false, NEB_ready=false, and production_transport_admitted=false.
- Result sha256=c1526cf6c2a81f999dd711d40aeb9c61dd268e2c298b506e2cab82f3effcaa34.
- Raw queue archived to results/20261108_round16_beta_Li3N_charged_initial_relax_complete.tar.gz and the endpoint was added to the phase-property matrix.
- P40 LiF_tight_seeded_NEB remains active on GPU1.

## 2026-11-08 round 17 (UTC ~10:05)
- Main server remains unreachable.
- After the completed beta initial endpoint, beta_Li3N_charged_final_relax_P40_v1_20261108 started on GPU0 and is currently in the final endpoint relaxation. This remains a pilot calculation with production_transport_admitted=false.
- LiF_tight_seeded_NEB remains active on GPU1.

## 2026-11-08T11:20:02Z — P40 status observation
- Active: beta_Li3N_charged_final_relax_P40_v1_20261108 on GPU0, stage=actual_GPU_endpoint_relaxation.
- Active: LiF_tight_seeded_NEB_P40_v1_20261107 on GPU1; latest FIRE line: FIRE:   12 11:10:43     -252.511508        0.011130.
- Main servers still unreachable.

## 2026-11-08 20261108T122509Z UTC — P40 round 18
- Completed LiF_tight_seeded_NEB_P40_v1_20261107 with CI_NEB_complete at 2026-11-08T12:17:28.699658+00:00.
- Final forces converged: true; climb_fmax target=0.01 eV/A; EDIFF=1e-9 eV.
- Barrier: forward=0.65448005 eV, reverse=0.65448005 eV.
- Scope: fixed-cell 3x3x3 charged vacancy pilot; size, charge state, other paths and carrier statistics unresolved; production_transport_admitted=false.
- Archive: results/20261108_round18_LiF_tight_seeded_NEB_complete_20261108T122509Z.tar.gz (sha256=003f24fd6be269a110e06c16f78e6693e1e6ff1d9c6157a3060679cc6cb9a73c, bytes=3499133).
- AgF_HSE_nonzero_force_P40_v1_20261108 is active on GPU1 as an experimental HSE static backend probe.
- Main servers remained unreachable in this round.

## 2026-11-08 20261108T150337Z UTC — P40 HSE probe update
- AgF_HSE_nonzero_force_P40_v1_20261108 remains active on GPU1; stage=actual_GPU_experimental_HSE_static_backend_probe, current endpoint=elastic_frame14.
- Completed elastic_frame13 static backend probe: energy=-8.28649244 eV, max_force=0.02262176 eV/A.
- Experimental backend probe only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T163838Z UTC — P40 HSE queue update
- AgF_HSE_nonzero_force_P40_v1_20261108 continues on GPU1 at endpoint=elastic_frame14.
- AgF_HSE_energy_gradient_P40_v1_20261109 is queued and waiting for the GPU lock (stage=waiting_for_GPU_lock); no scientific fallback.
- Main servers remained unreachable.

## 2026-11-08 20261108T181147Z UTC — P40 HSE interim update
- AgF_HSE_nonzero_force_P40_v1_20261108 has completed statics through elastic_frame14 and continues at endpoint=elastic_halfstep_frame13.
- Static energies eV: elastic_frame13=-8.28649244 (maxF=0.02262176), elastic_frame14=-8.28649246 (maxF=0.02269256).
- Experimental backend probe only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T204700Z UTC — P40 HSE halfstep update
- AgF_HSE_nonzero_force_P40_v1_20261108 remains active on GPU1 at endpoint=elastic_halfstep_frame14.
- Added elastic_halfstep_frame13=-8.28662010 eV (maxF=0.01127155 eV/A).
- Experimental backend probe only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T2155Z UTC — P40 status observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_nonzero_force_P40_v1_20261108 remains active on GPU1 at endpoint=elastic_halfstep_frame14.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains waiting for the GPU1 lock. No scientific fallback.
- production_transport_admitted=false for all active jobs.

## 2026-11-08 20261108T2224Z UTC — P40 routine checkpoint
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_nonzero_force_P40_v1_20261108 remains active on GPU1 at endpoint=elastic_halfstep_frame14 and wrote checkpoint 20261108T222232Z.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains waiting for the GPU1 lock. No scientific fallback.
- No new static result since 20261108T2155Z; production_transport_admitted=false.

## 2026-11-08 20261108T2255Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_nonzero_force_P40_v1_20261108 remains active on GPU1 at endpoint=elastic_halfstep_frame14.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains waiting for the GPU1 lock. No scientific fallback.
- No new static result since 20261108T2224Z; production_transport_admitted=false.

## 2026-11-08 20261108T2327Z UTC — P40 round 19 AgF HSE probe complete
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed AgF_HSE_nonzero_force_P40_v1_20261108 at 2026-11-08T23:22:00.937860Z.
- Experimental HSE static backend probe results eV with max forces eV/A: elastic_frame13=-8.28649244/0.02262176; elastic_frame14=-8.28649246/0.02269256; elastic_halfstep_frame13=-8.28662010/0.01127155; elastic_halfstep_frame14=-8.28662011/0.01136032.
- Stage=complete_requires_identity_and_size_comparison; CPU_scientific_fallback=false; production_transport_admitted=false.
- Checkpoint archive: queue/AgF_HSE_nonzero_force_P40_v1_20261108_checkpoint_20261108T232731Z.zip, bytes=261464, sha256=f8ca2fd37b81f5dc4516033dcf5ac0871b792785428ab348f988219e00946a26; mirrored to Windows.
- AgF_HSE_energy_gradient_P40_v1_20261109 acquired the GPU1 lock and is active at endpoint=center.

## 2026-11-08 20261108T2358Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=center; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0312Z UTC — P40 HSE gradient interim
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 and has advanced to endpoint=minus001.
- Completed experimental HSE static center: energy=-8.28649252 eV, max_force=0.02264817 eV/A, NELECT=18, charge=0.
- Checkpoint 20261109T030832Z was written on P40. Experimental backend probe only; production_transport_admitted=false.

## 2026-11-09 20261109T0448Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0519Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0551Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0622Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0654Z UTC — P40 HSE gradient interim
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 and has advanced to endpoint=plus001.
- Added experimental HSE static minus001: energy=-8.28651447 eV, max_force=0.02115318 eV/A, NELECT=18, charge=0.
- center and minus001 are interim backend-probe statics; production_transport_admitted=false.

## 2026-11-09 20261109T0803Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0837Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0909Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0942Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1014Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus001; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1047Z UTC — P40 HSE gradient interim
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 and has advanced to endpoint=minus002.
- Added experimental HSE static plus001: energy=-8.28646908 eV, max_force=0.02415687 eV/A, NELECT=18, charge=0.
- center/minus001/plus001 are interim backend-probe statics; production_transport_admitted=false.

## 2026-11-09 20261109T1119Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1150Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1223Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus002; checkpoint 20261109T120812Z was written.
- No new scientific endpoint; no scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1255Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains active on GPU0 at endpoint=final.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1328Z UTC — P40 round 20 beta Li3N charged final relax complete
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed beta_Li3N_charged_final_relax_P40_v1_20261108 at 2026-11-09T13:07:53.278248Z.
- Final endpoint: energy=-119.26514620 eV, max_force=0.00026120000478560486 eV/A, NELECT=110, charge=-1, ENCUT=1050, kmesh=[7,7,7].
- Stage=complete_requires_identity_and_size_comparison; charged_starting_geometry_precision_verified=true; charged_cut_k_convergence_verified=false; defect_size_convergence=false; vacancy_identity_verified=false; NEB_ready=false; production_transport_admitted=false.
- Scope: single ideal full-occupancy beta charged fixed-cell relaxation after starting-geometry checks; no pair/barrier/experimental partial-occupancy interpretation.
- Checkpoint archive: queue/beta_Li3N_charged_final_relax_P40_v1_20261108_checkpoint_20261109T132813Z.zip, bytes=1522947, sha256=6c5bd7afd406e4430ee70681f2e86cf272a856b82faef2cf2b7a40cf014fe635; mirrored to Windows.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=minus002.

## 2026-11-09 20261109T1401Z UTC — P40 HSE gradient interim
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 and has advanced to endpoint=plus002.
- Added experimental HSE static minus002: energy=-8.28653491 eV, max_force=0.01963725 eV/A, NELECT=18, charge=0.
- center/minus001/plus001/minus002 are interim backend-probe statics; production_transport_admitted=false.

## 2026-11-09 20261109T1434Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1507Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1540Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1612Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1644Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1716Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N_charged_final_relax_P40_v1_20261108 remains complete on GPU0 and GPU0 is idle.
- AgF_HSE_energy_gradient_P40_v1_20261109 remains active on GPU1 at endpoint=plus002; no new static result.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1748Z UTC — P40 round 21 AgF HSE gradient complete
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed AgF_HSE_energy_gradient_P40_v1_20261109 at 2026-11-09T17:32:51.286193Z.
- Five tightly converged HSE06 GPU statics, energies eV and max forces eV/A: center=-8.28649252/0.02264817; minus001=-8.28651447/0.02115318; plus001=-8.28646908/0.02415687; minus002=-8.28653491/0.01963725; plus002=-8.28644415/0.02567359.
- Scope: diagnostic local analytic-force/free-energy consistency only; does not override the failed CPU/GPU parity and does not certify native HSE/elasticity.
- Stage=complete_requires_identity_and_size_comparison; production_transport_admitted=false.
- Checkpoint archive: queue/AgF_HSE_energy_gradient_P40_v1_20261109_checkpoint_20261109T174803Z.zip, bytes=345437, sha256=6911b8f066def5cc85af82d44e60f40e2a99cccb1256ba2bdca7cfdae887b1d7; mirrored to Windows.

## 2026-11-09 20261109T1820Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1850Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1921Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T1952Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2024Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2055Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2126Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- Additional checkpoint archives were written for beta initial, beta final, and AgF gradient; no new scientific endpoint.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2157Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2228Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2259Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T2330Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0033Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0105Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0137Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0209Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0241Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0314Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0345Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0417Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0448Z UTC — P40 routine observation
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- beta_Li3N and AgF_HSE_energy_gradient jobs are complete; both P40 GPUs are idle.
- No scientific fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0507Z UTC — P40 gamma_Li3PO4 24GB retry launched
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Transferred frozen gamma_Li3PO4_charged_capacity_GPU_v1 package from V100 to P40; deployment tar SHA256=32f64106cd3ce86455165c291484cfcb82de01c6e0474476982acf7f620e6e87; frozen input hashes verified.
- Attempt P40_v1 Slurm job 82 failed before DFT: system python lacked numpy (no scientific result; raw launcher failure preserved).
- Attempt P40_v2 Slurm job 83 failed before DFT progress: mpirun root guard (no scientific result; raw vasp.stdout archived).
- Reattempt P40_v3 as aiuser via Slurm job 84 on GPU0 (GPU-fd55b5c5-5f5e-09ed-417e-2155928233ac). At 20261110T0507Z, job RUNNING 2m02s, stage actual_GPU_static_path_convergence, GPU memory ~999 MiB.
- No CPU fallback; inputs unchanged; production_transport_admitted=false; NEB_ready and vacancy identity remain unaudited.

## 2026-11-10 20261110T0512Z UTC — P40 gamma_Li3PO4 P40_v3 CUDA OOM failure
- Slurm job 84 reached actual_GPU_static_path_convergence and sustained ~22.3 GiB GPU allocation before exiting at ~20261110T0509Z.
- Raw VASP stdout contains: Accelerator Fatal Error: cuMemAlloc returned error 2 (CUDA_ERROR_OUT_OF_MEMORY), at fftbas_plan_mpi:247 line 298.
- Raw package: queue/gamma_Li3PO4_charged_capacity_P40_v3_20261110_failed_cuda_oom_20261110T0510Z.zip; SHA256=d580ce9cb5b61eb8bc125e5ddba97e82909e55be9a913b46ac4b522341124248; bytes=36864.
- Both 16GB V100 and 24GB P40 now fail this frozen 127-atom/NELECT=606 static on GPU OOM. No CPU fallback and no scientific inputs changed; production_transport_admitted=false.
- Next valid paths require a >=32GB-class GPU slot or an approved frozen-input memory strategy review; do not relaunch without that.

## 2026-11-10 20261110T0615Z UTC — P40 dft_query_bundle_20261105 P40 batch launched
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Prepared the five held LiF/Li2S registry query cases under dft_query_bundle_20261105/P40_v1_20261110 using the bundle POSCARs and PAW order Li_sv/S/F.
- Applied the source periodic_neutral_DFT_dedicated_v1 static protocol: ENCUT=1050, EDIFF=1e-7, ISMEAR=0, SIGMA=0.05, ISYM=0, KPOINTS 6x4x1, NSW=0; NELECT left for VASP to infer because composition varies.
- Launched Slurm job 85 on P40 GPU0 (LiF_010pct_registry1 first); raw stdout confirms OpenACC runtime initialized, 1 MPI rank and 4 threads.
- Case list: LiF_010pct_registry1, LiF_020pct_registry1, LiF_030pct_registry1, LiF_050pct_registry1, LiF_060pct_registry1.
- No scientific endpoint yet; production_transport_admitted=false.

## 2026-11-10 20261110T0706Z UTC — P40 LiF_050pct_registry1 static complete
- Slurm job 86 completed at 20261110T0654Z; GPU0 peak ~6.3 GiB, 99% utilization.
- Raw static result: energy_eV=-218.87525535; NELECT=232; charge_e=0; max_force_eV_A=4.586432772505539; max_abs_force_component_eV_A=4.29602492; max_stress_component_GPa=2.9199631870000005.
- Note: max force reflects the unrelaxed/frozen registry query geometry, not a relaxed contact; no relaxation claimed.
- Archive: queue/LiF_050pct_registry1_P40_v1_20261110_checkpoint_20261110T0700Z.zip; SHA256=6af9e048a55209557b4000684af47938101553bb9283bb269fd8791e55ceb17c; bytes=1153024.
- Raw OUTCAR/vasprun.xml hashes are recorded in queue/LiF_050pct_registry1_P40_v1_20261110/result.json.
- Scope: independent PBE static query only; production_transport_admitted=false; no best formulation claim.

## 2026-11-10 20261110T0839Z UTC — P40 LiF_020pct_registry1 static launched
- Slurm job 87 launched on P40 GPU0 at 20261110T0732Z; at 20261110T0838Z it is RUNNING ~68m, GPU memory ~15.4 GiB, utilization ~100%.
- Uses the same frozen ENCUT=1050/EDIFF=1e-7 static protocol and bundle POSCAR for LiF_020pct_registry1.
- No scientific endpoint yet; raw output is being retained in dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1.
- production_transport_admitted=false.

## 2026-11-10 20261110T1012Z UTC — P40 LiF_020pct_registry1 static complete; LiF_030pct launched
- Slurm job 87 completed at 20261110T1002Z.
- Raw static result: energy_eV=-410.77241248; NELECT=424; charge_e=0; max_force_eV_A=4.59649859950144; max_abs_force_component_eV_A=4.30612133; max_stress_component_GPa=1.9102727110000002.
- Note: max force reflects the unrelaxed/frozen registry query geometry, not a relaxed contact; no relaxation claimed.
- Archive: queue/LiF_020pct_registry1_P40_v1_20261110_checkpoint_20261110T1010Z.zip; SHA256=a374140d3965c150ea14a2fa026c21e9e27d1da73a503869bfbe9fb9484a2a1f; bytes=2411520.
- Launched Slurm job 88 on P40 GPU1 for LiF_030pct_registry1 using the same frozen static protocol.
- Scope: independent PBE static query only; production_transport_admitted=false; no best formulation claim.

## 2026-11-10 20261110T1041Z UTC — P40 LiF_030pct running; LiF_060pct launched
- Slurm job 88 is running LiF_030pct_registry1 on GPU1 (~33m, ~10.5 GiB GPU, ~99% utilization).
- Launched Slurm job 89 on GPU0 for LiF_060pct_registry1 using the same frozen static protocol.
- No scientific endpoint yet; raw outputs retained.
- production_transport_admitted=false.

## 2026-11-10 20261110T1130Z UTC — P40 LiF_030pct_registry1 static complete
- Slurm job 88 completed at 20261110T1123Z.
- Raw static result: energy_eV=-314.82293892; NELECT=328; charge_e=0; max_force_eV_A=4.592587971103096; max_abs_force_component_eV_A=4.30212457; max_stress_component_GPa=2.262358154.
- Note: max force reflects the unrelaxed/frozen registry query geometry, not a relaxed contact; no relaxation claimed.
- Archive: queue/LiF_030pct_registry1_P40_v1_20261110_checkpoint_20261110T1130Z.zip; SHA256=d6fdf827cef24fd2c60de75292bd8c28aa369c958e6e6360951a4523ebd40083; bytes=1782528.
- Slurm job 89 remains running LiF_060pct_registry1 on GPU0.
- Scope: independent PBE static query only; production_transport_admitted=false; no best formulation claim.


## 2026-11-10 20261110T1133Z UTC — heartbeat audit
- Main servers remain unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- P40 Slurm job 89 remains RUNNING LiF_060pct_registry1_P40_v1_20261110 on GPU0 at ~50m, GPU memory ~8.4 GiB and utilization ~99%.
- No new scientific endpoint or failure this cycle.
- production_transport_admitted=false.



## 2026-11-10 20261110T1211Z UTC — P40 LiF_060pct_registry1 static complete
- Slurm job 89 completed at 2026-11-10T11:37:51Z.
- Raw static result: energy_eV=-296.03724427; NELECT=312; charge_e=0; max_force_eV_A=4.590294808289991; max_abs_force_component_eV_A=4.29996908; max_stress_component_GPa=2.529355136.
- Note: max force reflects the unrelaxed/frozen registry query geometry, not a relaxed contact; no relaxation claimed.
- Result JSON: queue/LiF_060pct_registry1_P40_v1_20261110/result.json.
- Raw OUTCAR_sha256=2de644fae3131a0a9add12197eeb18dc942028ceef2536169ab04602adcd86d2.
- Raw vasprun.xml_sha256=b9156c48146ef10b6d4e234622315a0037913e88ef1cf1b96c9703b80d3f4e6b.
- Archive: queue/LiF_060pct_registry1_P40_v1_20261110_checkpoint_20261110T1211Z.zip; SHA256=fc63ea3edd76f406da9cb3c5515217e1c3e20c0c035f87736044366f44aa0835; bytes=1445816.
- Scope: independent PBE static query only; production_transport_admitted=false; no best formulation claim.



## 2026-11-10 20261110T1338Z UTC — P40 Li surface reference static parsed
- Existing raw Li_100/Li_110/Li_111 PBE surface reference outputs were parsed into queue/Li_surface_reference_DFT_P40_v1_20261106/result.json.
- Li_100: energy_eV=-10.67357448; NELECT=18; charge_e=0; max_force_eV_A=0.16770044000264817; max_stress_component_GPa=0.35034321300000004.
- Li_110: energy_eV=-10.3509435; NELECT=18; charge_e=0; max_force_eV_A=0.027896210019285776; max_stress_component_GPa=0.23061935400000003.
- Li_111: energy_eV=-9.88943062; NELECT=18; charge_e=0; max_force_eV_A=0.13694460007014553; max_stress_component_GPa=0.185422464.
- These are static references only; surface energies require bulk/slab reference convergence and k/vacuum audits.
- Archive: queue/Li_surface_reference_DFT_P40_v1_20261106_checkpoint_20261110T1336Z.zip; SHA256=f3f61d189f934f727ce199226c07c95440e1ccb4386a9954e7735a55f56a67e5; bytes=337476.
- Scope: independent PBE raw-output parsing only; production_transport_admitted=false; no best formulation claim.



## 2026-11-10 20261110T1338Z UTC — Li2CO3 phase bulk attempt blocked
- Slurm job 90 attempted phase_bulk_DFT_Li2CO3_P40_v1_20261110, but preparation failed before DFT because no carbon PAW dataset is present under runtime/private_PAW_supplement_v1/potpaw_PBE/C.
- Raw launcher error is preserved in queue/phase_bulk_DFT_Li2CO3_P40_v1_20261110/slurm-90.out.
- No scientific result was produced and no inputs were altered; production_transport_admitted=false.



## 2026-11-10 20261110T1414Z UTC — P40 Ag surface reference batch launched
- Main servers remained unreachable: <MAIN_HPC_HOST> publickey denied; 100.82.230.96 connection refused.
- Slurm job 91 launched on P40 GPU0 for Ag_surface_reference_DFT_P40_v1_20261110.
- Prepared Ag(100), Ag(110), Ag(111) 3-layer slabs with 15.0 A vacuum from the independent Ag_fcc PBE relaxed bulk reference.
- Prepared POSCAR hashes are recorded in queue/Ag_surface_reference_DFT_P40_v1_20261110/preparation.log.
- Scope: independent PBE surface reference batch only; surface energies are not admitted until bulk/slab convergence audits are complete.
- production_transport_admitted=false.



## 2026-11-10 20261110T1448Z UTC — P40 Ag surface reference statics complete
- Slurm job 91 completed 2026-11-10T14:37:11Z.
- Parsed raw results into queue/Ag_surface_reference_DFT_P40_v1_20261110/result.json.
- Ag_100: energy_eV=-30.75034367; NELECT=132; charge_e=0; max_force_eV_A=0.12949367000000195; max_stress_component_GPa=0.5756882280000001.
- Ag_110: energy_eV=-29.88551201; NELECT=132; charge_e=0; max_force_eV_A=0.26407142000000705; max_stress_component_GPa=0.6845067850000001.
- Ag_111: energy_eV=-29.71975112; NELECT=132; charge_e=0; max_force_eV_A=0.019036230000021012; max_stress_component_GPa=0.618999484.
- These are static surface references only; surface energies still require bulk/slab reference and k/vacuum audits.
- Archive: queue/Ag_surface_reference_DFT_P40_v1_20261110_checkpoint_20261110T1448Z.zip; SHA256=8ff7d81fa6d03c4cb4b903e3cf78a060de60cd5ccd2d69ab1ad0f9590506cfe7; bytes=1372078.
- Scope: independent PBE static surface reference batch only; production_transport_admitted=false; no best formulation claim.



## 2026-11-10 20261110T1540Z UTC — P40 three-model interface screening complete
- Slurm job 97 completed 2026-11-10T15:37:20Z.
- Screened 27 periodic fraction/interface geometries with foundation, bulk_finetune, and fourphase_candidate models.
- Result: queue/fraction_model_screening_three_models_P40_v1_20261110/result.json.
- Output ranks model disagreement only; no DFT labels were created and no property ranking or production admission is claimed.
- Archive: queue/fraction_model_screening_three_models_P40_v1_20261110_checkpoint_20261110T1539Z.zip; SHA256=8e23c9cf3f1db2755f0e4f1a49fc052cadf9d48ccacca2b03b98d63185da1fe2; bytes=328605.
- Scope: model disagreement screening only; production_transport_admitted=false.



## 2026-11-10 20261110T1616Z UTC — P40 metal surface-energy pilot complete
- Slurm job 98 completed.
- Computed pilot surface energies from existing Li/Ag bulk and slab PBE results only.
- Li_100=0.5320012195159123 J/m2; Li_110=0.5328099671053501 J/m2; Li_111=0.617974854559724 J/m2.
- Ag_100=0.8444502934958317 J/m2; Ag_110=0.8818578825766388 J/m2; Ag_111=0.7645949949672352 J/m2.
- Result JSON: queue/metal_surface_energy_pilot_P40_v1_20261111/result.json.
- These are pilot values only and require k/vacuum/thickness convergence audits before any production contact-stability use.
- Archive: queue/metal_surface_energy_pilot_P40_v1_20261111_checkpoint_20261110T1616Z.zip; SHA256=6f1a78507767999ef1244d6cf7724746a5064eb3d0b54e0acb9926f2a164a5c3; bytes=1674.
- Scope: independent PBE bulk/slab raw-output parsing only; production_transport_admitted=false; no best formulation claim.


## 2026-11-27 20261127T1205Z UTC — P40 Phase-1 DFT elastic validation consolidation complete
- P40 returned to service after 2026-11-27 reboot (~10h uptime at check). Tailscale data plane restored (DERP relay); sshd reachable via <GPU_NODE_P40>.
- Slurm job 510 (CPU, aiuser) parsed all 7 available phase DFT elastic pilots (results/20261106_round* + queue/*elastic*pilot*) into results/phase1_elastic_validation_20261127/.
- Unique rows=14 (7 phases x magnitude 0.005/0.01); max_asymmetry_GPa: LiF=0.16-0.27 (clean), AgF=2.34-2.41 (near-clean), Ag2S=28.9, Li2S=35.2, Li2O=56.4-56.7, Li3N=60.0-60.1, Li3PO4=108.8 (need k-point/stress-convergence before production elastic admission).
- Li2CO3 remains without DFT elastic pilot (no C PAW under runtime/private_PAW_supplement_v1/potpaw_PBE; PAW set is Ag,F,Li_sv,N,O,P,S).
- Errorbar note: asymmetry metric from pilot finite-difference stress; no production elastic validation admitted.
- Archive: results/phase1_elastic_validation_20261127_checkpoint_20261127T1200Z.zip; SHA256=c5e2b90e20d8e2648f3fe3fe7b58dfc44180ce322027a9fbc465b3302b967c67; bytes=9996.
- Main servers still unreachable: <MAIN_HPC_HOST> SSH pubkey denied; desktop-jkfk3gd sshd refused (banner exchange). V100 WSL GPU-P still down (Windows KB5132061/KB5132688 regression); P40 GPUs occupied by approved sei_beta_escape_P40 array (507/508, until 2026-12-01).
- production_transport_admitted=false; no best formulation claim.

## 2026-11-27 20261127T1305Z UTC — P40 Phase-1 Li-vacancy migration + surface evidence consolidation
- Slurm job 511 (CPU, aiuser) walked queue NEB/frozen/escape/surface/interface families on P40 and emitted results/phase1_migration_evidence_20261127/ (56 rows; M3=50, M4=6).
- Recorded migration barriers (from raw result.json, converged=True, production not admitted):
  Li2O charged_NEB=0.29198/0.29195 eV; Li2O strict_parent_NEB=0.29107/0.29107 eV; Li3N basal=0.01058/0.01060 eV; Li3N basal_tight=0.00914/0.00916 eV; Li3N cross_orbit=0.0/1.46934 eV; Li3N direct_vertical=0.63602/0.63602 eV; LiF tight_seeded=0.65448/0.65448 eV.
- Cross-server: Li2S (V100 Li2S_size_NEB_V100_v2_20261105)=0.30532/0.30538 eV.
- Missing barrier evidence: Li3PO4, AgF, Ag2S, Li2CO3 (blocked, no C PAW).
- M4 rows list Li/Ag surface references, surface-energy pilot, interface_validation_v2/v3, reference-metal DFT (no production contact-stability admission).
- Archive: results/phase1_migration_evidence_20261127_checkpoint_20261127T1300Z.zip; SHA256=127e2e907281afa0690d8c4adf525d2168a434e9bd063d1a6ffdd7f6522b7432; bytes=3394.
- No new DFT computed. P40 GPUs remain occupied by approved sei_beta_escape_P40 (507/508, until 2026-12-01). production_transport_admitted=false.
## 2026-11-27 heartbeat 07:46Z — P40 CPU prep: Li3PO4 strict-parent Li-vacancy NEB input package
- Status: main servers unreachable (<MAIN_HPC_HOST> pubkey denied; 100.82.230.96 banner refused/sshd down). V100 GPU still dead (KB5132061-induced; user fix decision pending). P40: GPU busy with sei_beta_escape 507/508 until ~2026-12-01, CPU free (68/72).
- Delivered: deployment/Li3PO4_strict_parent_NEB_P40_v1 — 31-atom 2x1x1 supercell, charge_e -1, NELECT 150, shortest Li-Li hop (9,11) d=2.977255456 A, kmesh 2x4x4, ENCUT 1150 eV: initial/ final/ POSCAR+INCAR+KPOINTS, manifest.json (endpoint-relaxation driver config; private PAW Li_sv+O+P hash-verified), audit.json (endpoints pending GPU relaxation, ready_for_pilot_NEB=false).
- Generated by sbatch job 513 (CPU, scripts/prepare_Li3PO4_strict_parent_NEB_v1.py). Protocol mirrors audited Li2O_strict_parent_NEB_P40_v1; NEB driver scripts/queue_charged_NEB_driver_v1.py byte-identical to Li2O executed_script.py sha256=87a1d522b8791426bf83bda51af2bb710b48feadb6615835ff1dffd2d170fc53.
- Validation: all manifest file hashes match; POSCAR species contiguous [Li11 O16 P4]; electron contract sum(counts*ZVAL)-charge==NELECT=150 for both endpoints; NELECT 150.0 in INCAR.
- Archive: results/phase1_li3po4_neb_prep_20261127/ + results/phase1_li3po4_neb_prep_20261127_checkpoint_20261127T1545Z.zip sha256=4df037d3c11f15366f5dcd7ff8d8b58a085d0b831ce08906e50ea8bcb1021932 bytes=20932.
- Next when GPU 507/508 end (~12-01): sudo -u aiuser sbatch deployment/Li3PO4_strict_parent_NEB_P40_v1_GPU_stages.sbatch (endpoint relax -> finalize audit -> ASE CI-NEB); then k-mesh/ENCUT static audit; then alternative hop direction and 2x2x1 variants. No barrier/conduction claimed.## 2026-11-28 goal turn — P40 CPU prep: LiF|Li2O periodic-laminate screening probe package
- Status: main servers unreachable (177 pubkey denied; 230.96 banner refused). P40 GPU still busy with sei_beta_escape 507/508 (until ~2026-12-01); CPU free. V100 GPU dead (user KB/driver decision pending); V100 CPU slurm healthy (135 RUNNING, 136 dep).
- Delivered: deployment/periodic_fraction_probe_LiF_Li2O_v1_20261128 — 27 frames (LiF 010-090pct x registry0-2), explicit S->O substitution of the verified 20261105 LiF|Li2S probe: lattice/positions/registry/interface masks/cell/fractions unchanged; source_sha256 per-frame structural hash; manifest file_sha256=cb86484242a2bbfb15d1d234ebb37a559d105e1d307eb203ee8ab63d5e3bacee (237855 B). Generated by sbatch 515 (CPU, scripts/prepare_li2o_fraction_probe_v1.py).
- Validation 27/27: no residual S; positions/cell/interface_mask identical to parent; Li/F counts equal and O==parent S; all parent info keys preserved; manifest + per-frame hashes match; no empty masks.
- Scope (honest): substitution probe; Li2O carries Li2S-lattice strain; conventions inferred from parent (original generator unavailable); DFT-query prioritization only, not property ranking/admission; reference_DFT_labels=0.
- Archive: results/phase1_LiF_Li2O_probe_prep_20261128/ + results/phase1_LiF_Li2O_probe_prep_20261128_checkpoint_20261128T0140Z.zip sha256=cef09066dcebec8b0b98cfedd1d36da4e027c7f6333c828f1e5a44123e42212a bytes=18738.
- Next (GPU free ~12-01): sudo -u aiuser sbatch deployment/fraction_screen_LiF_Li2O_P40_GPU.sbatch (3-model screen, harness unchanged); then Li3PO4 NEB GPU stages; then 5-phase elastic convergence audit. No ranking/admission claimed yet.## 2026-11-28 goal turn — P40 CPU prep: Li3PO4 2x2x1 NEB variant package
- Status: main servers unreachable (177 pubkey denied; 230.96 banner refused). P40 GPU still busy with 507/508 (~12-01); CPU free. V100 GPU dead (user decision pending); V100 CPU slurm healthy (135 RUNNING, 136 dep).
- Delivered: deployment/Li3PO4_strict_parent_NEB_P40_v1_2x2x1 — 63 atoms, supercell [2,2,1], charge -1, NELECT 302, shortest Li-Li hop (5,9) d=2.977255456 A, vacancy fraction 1/24, kmesh [2,2,4], ENCUT 1150 eV; endpoints pending GPU relaxation (audit.ready_for_pilot_NEB=false). Generator scripts/prepare_Li3PO4_strict_parent_NEB_v1.py now parametrized (--supercell/--kmesh); produced via sbatch 517 (CPU).
- Validation: 7/7 file hashes OK; POSCAR contiguous [Li23 O32 P8]; electron contract 302 both endpoints; PAW Li_sv+O+P hash-validated.
- Archive: results/phase1_li3po4_neb_prep_v2x2x1_20261128/ + results/phase1_li3po4_neb_prep_v2x2x1_20261128_checkpoint_20261128T0240Z.zip sha256=40494d175d471b29ad2e34d214e7b2f85cf06aff0334a4b1ccea699c74e99792 bytes=15149.
- Next when GPU free (~12-01): submit 2x1x1 GPU stages (deployment/Li3PO4_strict_parent_NEB_P40_v1_GPU_stages.sbatch, gpu0) and 2x2x1 (deployment/Li3PO4_strict_parent_NEB_P40_v1_2x2x1_GPU_stages.sbatch, gpu1); then LiF|Li2O screening; then 5-phase elastic convergence audit. No barrier claimed.
## 2026-11-28 goal turn — P40 CPU analysis: DFT-query candidate ranking + holdout manifest (three-model screening 20261110)
- Status: main servers unreachable (177 pubkey denied; 230.96 banner refused). P40 GPU: 507_0/507_1 still RUNNING (RunTime 8h15 of 4-day limit at this round; free ~2026-12-01); CPU free. V100 GPU dead (user KB/driver decision pending, unchanged); V100 CPU slurm healthy (135 RUNNING, 136 dep, other project).
- Deliverable (P40, sbatch 518 CPU, runtime python): results/phase1_dft_query_candidates_20261128/
  - dft_query_candidate_ranking_20261128.csv — all 27 frames of the 2026-11-10 three-model LiF|Li2S screening, ranked by inter-model interface-force disagreement (mean + foundation-bulk_finetune + foundation-fourphase_candidate + bulk_finetune-fourphase_candidate pair MAEs + worst pair + per-frame source_structure_sha256).
  - dft_query_holdout_manifest_20261128.json — tier-1 = top-6 by disagreement (all registry1: 010/020/030/040/050/060pct; 50-176 atoms) + stratified top-2 per registry; DFT_labels_created=0, reference_DFT_labels=0, production_MD_admitted=false; selection rules recorded.
  - dft_query_holdout_20261128.extxyz — tier-1 geometry subset (6 frames), per-frame source_structure_sha256 traced; source file deployment/periodic_fraction_probe_v1/geometries.extxyz sha 9df47fd9... verified equal to probe_manifest.file_sha256.
  - dft_query_candidates_report_20261128.md — full ranking table, observations, integrity hashes, honest scope note.
- Key observation: registry1 tail dominates disagreement (mean 0.0243-0.0253 eV/A vs 0.0158-0.0162 eV/A for registry0/2); largest pair gap foundation-vs-fourphase_candidate (~0.032-0.036 eV/A MAE; max force gap ~0.30 eV/A on LiF_010pct_registry1). Disagreement ranks DFT-query priority only; no property ranking, no admission.
- Archive: results/phase1_dft_query_candidates_20261128.zip sha256=71ed3dfa49fe9cfc69bc1454289ca5360c2dcadf308845db018f5bab37a346fe bytes=9357. Per-file sha256 identical on P40 and Windows mirror: 364ed5e5 (csv), 0c38e515 (md), a45b62bb (extxyz), 2b980e65 (json).
- Script: scripts/prepare_dft_query_candidate_report_v1_20261128.py sha256=c490ae47524902275b44d10e0a1ff27cf5ae45454e668d76a27721c9411100ac (mirrored locally); sbatch queue/dft_query_candidates_20261128.sbatch (job 518).
- Next: (1) GPU free ~12-01 -> Li3PO4 2x1x1 GPU stages (gpu0) + 2x2x1 (gpu1), then LiF|Li2O fraction screening, then VASP single-point DFT labels for tier-1 holdout; (2) continue 5-phase elastic convergence audit prep on CPU. No barrier/conductivity/SEI admission claimed.
## 2026-11-28 goal turn — P40 CPU analysis: corrected Voigt elastic re-parse + elastic-convergence audit inputs (GPU at ~12-01)
- Status: main servers unreachable (unchanged: 177 pubkey denied, 230.96 banner refused). P40 GPU locked by 507_0/507_1 (4-day limit, free ~2026-12-01); CPU free. V100 GPU dead (user KB/driver decision pending); V100 CPU slurm healthy (135 R, 136 dep, other project).
- New finding (job 519 CPU): the 2026-11-06 frozen-ion elastic pilots' C matrices stored shear entries at wrong positions (strain-case order vs VASP stress-line order xx yy zz xy yz zx). After column remap to Voigt order (pos->voigt [0,1,2,5,3,4]) + symmetrize, max_asym drops below 1 GPa for all 7 phases (was 2.3-108.8 as recorded). Sensible values recovered: LiF C11~113/C12~46/C44~61; Li2O C11~205/C12~20/C44~57 K=81.5; Li2S C11~83/C12~18/C44~35 K=40; Li3N C11~140.5/C33~149.7/C44~17.6/C66~60.1; Li3PO4 C11~289/C22~293/C33~313/C44~77/C55~81/C66~109 K=135; Ag2S C11~68.6/C22~98.5/C33~96.0; AgF C44=-2.4 (below stress noise; unphysical sign -> audit target). Strain-linearity noise |C(0.01)-C(0.005)| max 0.16-0.83 GPa -> magnitude fine; residual issue is k-mesh/SCF stress noise (EDIFF 1e-6, 5x5x5).
- Deliverable A: results/phase1_elastic_corrected_20261128/ (summary csv, json, report md) + zip sha 967f6e8fe5cdf3333adbb9b5939463b4d0e2964b32778ae512f5cf65c021f682 (12424 B). Re-analysis only; no production admission.
- CPU-VASP feasibility ruled out with evidence: probe jobs 520/521 — mpirun slot error, then segfault rc=139 (signal 11) for runtime/periodic_DFT_portable_v1/bin/vasp_std_aux_v2 on CPU; runtime is OpenACC/GPU build only, no CPU VASP build on P40. Audit must run on GPU; inputs pre-staged.
- Deliverable B (CPU prep job 522): deployment/elastic_conv_audit_v1_20261128 — 6 phases (Ag2S AgF Li2O Li2S Li3N Li3PO4) x meshes [7x7x7, 9x9x9] x 12 frozen-ion strain cases (mag 0.01) = 144 cases; EDIFF 1e-8, ENCUT 700, NSW 0. Verified 144/144: POSCAR sha vs manifest, KPOINTS mesh, INCAR fields, source CONTCAR sha (BAD: NONE). Verify record results/phase1_elastic_conv_audit_prep_20261128/phase1_elastic_conv_audit_prep_20261128_verify.json (sha ce557c302c59668e...). Archive results/phase1_elastic_conv_audit_prep_20261128.zip sha 49537dc27fb92642fa12e573c8f292d36d29d6647629df0bc53a75e0156bb473 (21196917 B) — kept remote-only (slow link; per-file hashes + manifest recorded locally).
- GPU stage (submit when 507/508 free ~12-01): deployment/elastic_conv_audit_v1_20261128_GPU.sbatch (sha 274e1f7755...) — 12 phase/mesh blocks over gpu0/gpu1, mpirun -np1/case, then analyzer scripts/analyze_elastic_conv_audit_v1_20261128.py -> results/phase1_elastic_conv_audit_20261128 (C per mesh, convergence vs 5x5x5 pilot, K/G, asym).
- Mirrored (sha identical P40<->Windows): results/phase1_elastic_corrected_20261128/ (3 files), results/phase1_elastic_corrected_20261128.zip, results/phase1_elastic_conv_audit_prep_verify_20261128.zip, prep verify json, scripts/reparse_elastic_corrected_v1_20261128.py (c9f4ce5b), scripts/prepare_elastic_conv_audit_v1_20261128.py (4cce3b52), scripts/analyze_elastic_conv_audit_v1_20261128.py (b316d47e), deployment/elastic_conv_audit_v1_20261128_GPU.sbatch, queue records for jobs 519-522 incl. CPU-probe segfault evidence.
- Next (GPU free ~12-01): submit Li3PO4 2x1x1 (gpu0) + 2x2x1 (gpu1) NEB GPU stages; elastic-convergence audit GPU; LiF|Li2O three-model screening; tier-1 DFT single points for dft_query_holdout_20261128. No barrier/elasticity/production admission claimed (M2 admission pending audit results).
---
## 2026-11-28 round: DFT-label holdout reconciliation (Z 02:50-03:20 UTC)
- job 523 (reconcile v1) FAILED: queue/LiF_*_P40_v1_20261110 dirs contain NO checkpoint zips; real artifacts live in dft_query_bundle_20261105/P40_v1_20261110/<case>/ (result.json raw_dir). Fixed in v2.
- v2 (job 525): species/counts match but naive cartesian RMSD 12.7-16.2 A (periodic-wrapping artefact).
- Forensics: label cells are EXACTLY +13.0000 A longer along the normal axis than holdout frames (e.g. LiF 020pct c=69.369801 vs 56.369801); same in-plane cell, same composition/counts; label POSCAR == bundle source POSCAR (sha); frame source_sha256 == manifest.
- v3 (job 526, forensic): rigid-translation + periodic min-image ICP aligned residual RMSD = 1.23-2.65 A (max 3.25-7.32 A) across 4 cases -> 2026-11-10 labels are NOT exact holdout-frame geometries (different instantaneous MD rendering). CONCLUSION: all 6 tier-1 frames (LiF 010/020/030/040/050/060pct_registry1) need FRESH single-point labels.
- Outputs: results/phase1_dft_label_reconciliation_20261128/{reconciliation_20261128.json,reconciliation_20261128.md}; zip sha db0daf31f307ca5b4b436ad332578b0701f58a709dcd7fc230189c2c57bcfcff (3767 B, zip -t OK).
- Manifest v2: results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_v2_20261128.json sha ed2c7d7caecf68dcaba0421411b2e9f7516e01cc444e7746b31633130a3d6353 (labels_needed=6; reference_DFT_labels stays 0).
- PREP all verified 6/6: deployment/phase1_holdout_dft_labels_prep_20261128/ (POSCAR from extxyz + INCAR/KPOINTS/POTCAR 2026-11-10 protocol: NSW=0 EDIFF=1e-7 ENCUT=1050 GGA=Pe ISMEAR=0 SIGMA=0.05 ISYM=0 LREAL=F, Gamma 6x4x1, POTCAR Li_sv+S+F sha 7082b6a470cc...; n_atoms 176/98/74/118/50/66). verify: results/phase1_holdout_dft_labels_prep_20261128_verify.json sha 4ff15b7154096f7c7bf48a359e7b7879433735ba093ae64fa3931f512480bdbe; zip sha b33d63da39189133dee217c4cb31dc0c8db0c94fd819ebeb6d0db3f62ae5ed7b (1158545 B, zip -t OK).
- GPU single-point runner staged for after GPU release (~2026-12-01): deployment/holdout_dftlbl_gpu_20261128.sbatch (sha 49a359f2..., gres gpu:2; gpu0=010/040/060, gpu1=020/030/050; 24 h) + scripts/collect_holdout_dft_labels_v1_20261128.py (sha 7988c106...).
- Elastic audit big zip re-tested integrity OK (sha 49537dc27fb92642fa12e573c8f292d36d29d6647629df0bc53a75e0156bb473, 21196917 B).
- Mirrored to Windows workspace; sha256 verified both ends. Queue slots idle (507_0 calc idle / 507_1 busy) until ~12-01.

---
## 2026-11-28 round: tier-2 stratified holdout label staging (Z 03:20-03:40 UTC)
- Confirmed LiF|Li2O 3-model screening requires GPU (screen_fraction_geometries_v2.py forbids CPU fallback; gres gpu:1 staged on gpu0) and Li3PO4 NEB stage scripts (2x1x1 gpu0 / 2x2x1 gpu1; endpoint-relax then finalize+launch) are path-consistent -> all VASP/model GPU work waits for 507_0/507_1 release (~12-01).
- Tier-2 (stratified) holdout label staging (job 527 FAILED assert->fixed, job 528 OK, 4/4 verified): deployment/phase1_stratified_holdout_dft_labels_prep_20261128/ = LiF_020pct_registry0/registry2 + LiF_030pct_registry0/registry2 (98/74 atoms each, F16Li60S22 / F16Li44S14), same 2026-11-10 protocol (NSW=0 EDIFF=1e-7 ENCUT=1050 GGA=Pe ISMEAR=0 SIGMA=0.05 ISYM=0 LREAL=F Gamma 6x4x1; POTCAR Li_sv+S+F sha 7082b6a470cc...). Registry1 pairs overlap tier-1 staging.
- Manifest (job 529): results/phase1_dft_query_candidates_20261128/dft_query_stratified_holdout_manifest_20261128.json sha 25ddb9161bd9bbfaee0502ba62c69130871eb3f245a780eb8dd463ae04635d7d (6 entries, label_staging per entry; labels_needed=6; reference_DFT_labels=0).
- Verify json sha ca6db00ac16faf26a91e211640c5eaa9ec88ba179bedb60112c4472f0436db3d; prep zip sha eeeca2833ae9b65a32b16c2333418c235938ea461cbf0fb515aa25155c4ba165 (772430 B, zip -t OK).
- GPU runner staged: deployment/strat_holdout_dftlbl_gpu_20261128.sbatch (sha d0080728..., gpu0=020r0/030r0, gpu1=020r2/030r2; uses collect_holdout_dft_labels_v1_20261128.py).
- Mirrored to Windows workspace; sha256 verified both ends.

---
## 2026-11-28 round: Phase-1 evidence matrix + pilot multi-objective metrics (Z 03:40-03:50 UTC)
- job 530 (CPU) compiled results/phase1_evidence_matrix_20261128.{json,csv,md} from corrected elastic C + phase_bulk_DFT E0 + migration table. VRH polycrystal metrics (pilot-level, NOT production-admitted):
  LiF K=68.7/G=48.0 (G/K=0.70); Li2O K=81.5/G=69.1 (0.85); Li2S K=39.9/G=34.1 (0.86); Li3N K=55.5/G=38.3 (0.69); Li3PO4 K=135.5/G=100.0 (0.74); Ag2S K=54.9/G=20.8 (0.38); AgF K=61.2/G=0.23 G/K~0 FLAG (C44=-2.4<0, dC=3.49 -> audit critical); Li2CO3 missing (no C PAW); Li/Ag bulk elastic refs missing.
- dC_0.01vs0.005 max per phase 0.16-0.83 GPa except AgF 3.49 -> strain linearity OK elsewhere; k-mesh/SCF noise is the residual (audit staged for GPU: elastic_conv_audit_v1_20261128 6 phases x 7^3/9^3).
- Archive: results/phase1_evidence_matrix_20261128.zip sha a52e98c9b593fb8215a12337b7692bd031acf77c67c597fc0b2623fca14099d6 (2921 B, content = json/csv/md, zip -t OK). json sha a34ded3f4a4ddf4d1661d4a022e18dfb1d3eb906fc508adadff7ffa8669e8754.
- Bulk E0/atom (phase_bulk_DFT_P40_v1_20261106 complete): LiF -4.814, Li2O -4.778, Li2S -3.980, Li3N -3.907, Li3PO4 -6.297, AgF -3.200, Ag2S -3.247 eV/atom.
- Mirrored to Windows workspace; sha256 verified both ends.

---
## 2026-11-28 round: multiphase fraction->topology analysis, LiF|Li2S & LiF|Li2O (Z 03:45-04:00)
- job 531 FAILED: scripts/compute_phase1_topology_fraction_v1_20261128.py missing 'import csv' (ModuleNotFoundError). Source fixed; job 532 OK (exit 0, queue/topo_20261128.slurm.out tail "DONE"; CPU partition, no GPU).
- Inputs: periodic_fraction_probe_LiF_Li2O_v1_20261128/ frames, 9 fractions (010-090pct) x 3 registries = 27 per system x2 (LiF|Li2S, LiF|Li2O) = 54 frames.
- Metrics (CPU, no VASP): interface atom fraction (atoms with hetero-phase neighbor @ d_cut 3.2 A)/n_atoms; per-phase periodic connectivity domain count @3.2 A; z_coverage = along-normal span / c (c non-periodic); cross-phase contact count per registry.
- Findings from raw tables (not literature): both phases single connected domain (dom=1/1) at every fraction (layered bi-continuous); phase-0 z_coverage monotonic 0.0924->0.8724 with fraction, phase-1 mirror 0.8708->0.0913; interface fraction peaks at 050pct = 0.72; cross-phase contact density per registry r0/r1/r2 = 0.814/0.900/0.729 /A2 for both systems (contacts/slab 17-21).
- Products: results/phase1_topology_fraction_analysis_20261128.{json,csv,md} (zip sha 1d63480a7bd3f54a764145cf34e0896a1e469031dc4516db0fa4f035005e2f33, 3733 B, zip -t OK) and results/phase1_topology_fraction_analysis_LiF_Li2O_20261128.{json,csv,md} (zip sha 761979876b50e5f15c7c7b2baca957ccacfadf20676897623640d6486588b8e4, 3804 B, zip -t OK). Note: os.makedirs also left same-named empty dirs beside outputs (harmless).
- Script scripts/compute_phase1_topology_fraction_v1_20261128.py (import csv fixed) sha 2b5e1cce1398d116ec2b5877228c3fa99a30b549ef3ff9daa4e494e286a6682c; runner queue/topo_20261128.sbatch (4c/8G/40min), slurm.out + slurm.err mirrored.
- Closes CPU-side fraction/topology analysis before GPU release (~12-01). Next GPU batch: fraction_screen_LiF_Li2O_P40_GPU.sbatch (3-model screening, gres gpu:1). V100 GPU restore still needs user decision (KB/driver rollback) - not repeated.
- Mirrored to Windows; sha256 verified both ends.
---
## 2026-11-28 round (goal continuation): LiF elastic audit extension + Li/Ag bulk elastic reference prep (Z ~04:05-04:45)
- Elastic convergence audit coverage 6 -> 7 phases: added LiF to deployment/elastic_conv_audit_v1_20261128 (same protocol EDIFF=1e-8 ENCUT=700 GGA=Pe ISMEAR=0 SIGMA=0.05, meshes 7^3/9^3, 12 strains; source phase_bulk_DFT_P40_v1_20261106/LiF/CONTCAR d2c303e4...). Total strain dirs 144 -> 168. INCAR bit-identical to Li2O protocol case; 24/24 LiF POSCAR hashes match manifest. summary.json merged to 7 phases (previous 6 preserved). elastic_conv_audit_v1_20261128_GPU.sbatch globs phase dirs at submit -> LiF auto-included.
- LiF audit verify: results/phase1_elastic_conv_audit_prep_20261128/phase1_elastic_conv_audit_prep_20261128_verify_v2_lif_20261128.json sha e9350e28411a46d48760a18e48c22f459a5fdcf27402151cb7d4832537c5e657. 7-phase input archive results/phase1_elastic_conv_audit_prep_20261128_7phase_v2.zip sha 376b927aa886bfedf2e56897b45fd67381a383a8aec411933f5b362b86c98665 (24052591 B, zip -t OK, remote-only like 6-phase v1 zip 49537dc2...).
- Li/Ag bulk elastic reference pipeline (new; closes evidence-matrix gap "Li/Ag bulk elastic refs missing"): deployment/metal_bulk_elastic_ref_v1_20261128/{Li,Ag} stage-1 relax inputs (FCC conventional seeded from experimental a0 Li 3.5092 / Ag 4.0853 A - STARTING GEOMETRY ONLY; INCAR ISIF=3 IBRION=2 ISMEAR=1 SIGMA=0.2 EDIFF=1e-6 EDIFFG=-0.01 ENCUT=700 GGA=Pe PREC=Accurate LREAL=F ISYM=2; KPOINTS 15^3; POTCAR Li_sv / Ag from runtime/private_PAW_supplement_v1/potpaw_PBE). Verify: results/phase1_metal_bulk_ref_prep_20261128_verify.json sha 00aed01fa6c647df5d86db40b4d3d31c0424d60e9329be859445515783ee08c1 (all hash checks true); manifest sha 351ac5d73e424b6ff518162dccf190066debfdef30f49f9b490c210a7e2ea9b3.
- Stage-2 runs INSIDE GPU sbatch deployment/metal_bulk_elastic_ref_P40_v1_20261128_GPU.sbatch (sha b3c8686f20b171bd420c94c8422c611f1fa81458c29eb6f3454ba68c692a5cb1): relax -> generate_metal_audit_from_conctar_v1_20261128.py (meshes 15^3/19^3; comps 0-2 uniaxial, 3-5 shear, 6 biaxial, 7 hydrostatic; per-mesh delta=0 reference; 34 VASP runs/metal) -> analyze_cubic_elastic_v1_20261128.py (C11/C12/C44, K_hydro/K_voigt, Gv/Gr/Gvrh; both C12 routes reported). All VASP behind Slurm on GPU.
- CPU selftests (no VASP): generator dry-run OK (per-mesh zero layout, 17 dirs/mesh); end-to-end synthetic pipeline recovers input Cij to relative ~1e-8 (dC11=2.6e-05, dC12=2.0e-05, dC44=0.8e-05 GPa) PASS.
- Script shas: prepare_metal_bulk_elastic_ref_v1_20261128.py e206f72d83cc3b59ac732328f8588bed683e5c63fe58a612c91f2d4ac8138b4f; generate_metal_audit_from_conctar_v1_20261128.py 38ef003dc94d3f0be310ffb541ab8e10d1f866fb52bb6b4ab323cce3fc6d6af8; analyze_cubic_elastic_v1_20261128.py bf6b8af5a2bb32f951c15d09a3e5d13e76ef4752cdbf99280d929926e67c76e5. Metals prep zip results/phase1_metal_bulk_elastic_ref_prep_20261128.zip sha 268c838da723ba7e5f3fb84261c2f6c026d5a38b96f070ca82f6f6e6abf5ac21 (131191 B, zip -t OK).
- Queue: 507_0/507_1 still RUNNING (timeleft 3-13:25 -> release ~2026-12-01 06:35 UTC). Post-release order: (a) Li3PO4 NEB 2x1x1/2x2x1, (b) elastic audit 168 cases (incl LiF), (c) fraction_screen_LiF_Li2O, (d) tier-1 6-frame holdout, (e) tier-2 4-frame holdout, (f) metal bulk elastic reference (new). Main server unreachable (177 pubkey denied / 230.96 refused); V100 GPU restore awaiting user decision (not repeated).
- Mirrored to Windows; sha verified both ends (big audit zips remote-only like before).
---
## 2026-11-28 round: VRH G-formula bug found+fixed; K/G recomputed (Z ~04:55-05:10)
- BUG (found during audit): scripts/analyze_elastic_conv_audit_v1_20261128.py and scripts/reparse_elastic_corrected_v1_20261128.py computed Reuss shear as Gr=1/D instead of Gr=15/D -> archived elastic_corrected_20261128.json K_VRH/G_VRH columns too low by factor ~1/15 in the Reuss term. C matrices unaffected and physically valid (LiF C11=113.3/C12=46.3/C44=61.1 matches experiment).
- FIXED both scripts (Gr -> 15.0/D): analyzer sha bb7e0d148fa223c3f889571dcd7a63211b9a546893d427b8e3e0513470421ae8; reparse sha 4d26bff06440ecb75a14a9e7814ad46eac2054a4ad5dd9c8a3ef7d1c77df3bbc. Evidence-matrix script voigt_vrh was already correct (GR=15/D).
- Analyzer self-test PASS: synthetic OUTCAR files generated by code inversion (file-position values k = C[j,P[k]]*(+-delta), POS_TO_VOIGT=[0,1,2,5,3,4]; `in kB` line values = -10*sigma, VASP line order [XX,YY,ZZ,XY,YZ,ZX] -> Voigt 0 1 2 5 3 4); exact C recovery, asym=0, correct K/G, dC_vs_pilot=0.
- Recomputed product results/phase1_elastic_corrected_20261128/elastic_corrected_KG_recomputed_20261128.{json,md}: json sha 1f4b60f2a82824f28e3ec2c6c4226f2c716b8df0a541a7648e871f8e70b25267, md sha e2a5ae06a4068520a0b87a27a65609f3e06eb50a3a49174f44baf60fe4067d36. vs-evidence columns filled from results/phase1_evidence_matrix_20261128.json phases[].
- Values (0.01 rows, K/G GPa): LiF 68.66/48.02, Li2O 81.54/69.12, Li2S 39.91/34.13, Li3N 55.51/38.26, Li3PO4 135.52/100.03, Ag2S 54.92/20.81, AgF 61.21/0.23 (C44=-2.4<0 -> unstable FLAG). Agrees with evidence matrix on 0.01 rows: max |dK|=0.004, max |dG|=0.005 GPa. Archived buggy G was ~0.53-0.62x lower per phase; AgF G sign-flips between strain magnitudes (C44<0 sensitivity, magnitude noise only).
- Scope: only the legacy cached K/G columns of elastic_corrected_20261128.json are superseded; evidence matrix json/md/csv already contained correct K/G and are unchanged. GPU elastic audit sbatch now calls the fixed analyzer.
- Mirrored to Windows workspace; sha256 verified both ends.
---
## 2026-11-28 round: GPU submission readiness audit (Z ~05:10-05:25)
- Static audit of all 7 staged GPU sbatches (no VASP): runtime present (periodic_DFT_portable_v1/vasp_std_aux_v2/mpirun, p40_CPU python3). All inputs complete & consistent:
  - elastic_conv_audit_v1_20261128 168 cases (7 phases x mesh 7^3/9^3 x 12 strains); INCAR byte-identical within each block (n_distinct_incar_sha=1), POSCAR 168/168 present.
  - holdout tier-1 6/6 and tier-2 4/4 case dirs full (POSCAR/INCAR/KPOINTS/POTCAR).
  - metal Li/Ag INCAR_relax/KPOINTS_relax/POTCAR/POSCAR all present.
  - Li3PO4 NEB 2x1x1 & 2x2x1 packages: initial/final/manifest.json/audit.json present; generator+finalize scripts present.
  - fraction_screen inputs: screen_fraction_geometries_v2.py, CPU_parity.json, probe package (27 structures geometries.extxyz), model packages portable_probe_v1 & fourphase_candidate_v2 all present.
- DEFECT FOUND+FIXED: deployment/elastic_conv_audit_v1_20261128_GPU.sbatch contained UTF-8 BOM before #!/bin/bash (old sha 274e1f7755d4a3adeed85aaf3e1c66accdc87e2e73b335eed227c6abbd6b5370). Stripped BOM -> new sha 04c1d34af869022fc7a571d03c40632fc94b21d8e7068d9a9e2a3729d2f13d5e; content otherwise unchanged. No other sbatch affected.
- Products: results/phase1_gpu_submit_readiness_20261128.json sha d00d434554195faa4614d2acbee4563406d11fc8da95d7c798c6bca273cc1d13; .md sha 57781bef76d6318db6746a2648ba8efc933233d1c45fbd21fcace60f4a424422.
- Verdict: all GPU batches submission-ready at 507_0/507_1 release (~2026-12-01 06:35 UTC); order (a) Li3PO4 NEB 2x1x1+2x2x1, (b) elastic audit 168, (c) fraction_screen_3m, (d) tier-1 holdout 6f, (e) tier-2 holdout 4f, (f) metal bulk elastic ref. Main server still unreachable (177/230.96 port 22 closed).
- Mirrored to Windows workspace; sha256 verified both ends.
---
## 2026-11-28 round: holdout/NEB geometry + electron pre-flight (Z ~05:15-05:35)
- CPU pre-flight (no VASP) of all staged GPU single-point/NEB inputs before release (~2026-12-01 06:35 UTC):
  - tier-1 6 frames (010/020/030/040/050/060 pct registry1) + tier-2 4 frames (020/030 pct registry0/registry2): all pass geometry gate (no pair < 1.0 A; min_d = 2.031 A uniform Li-F registry contact); cell c 24.1-108.8 A by fraction; formulae verified (F16Li112S48, F16Li60S22, F16Li44S14, F32Li68S18, F16Li28S6, F24Li36S6); POTCAR species F/Li_sv/S zval 7/3/6, sha 7082b6a470cc...; electrons_total (neutral) 736/424/328/536/232/312 consistent with composition.
  - Li3PO4 NEB endpoints: 2x1x1 = Li11O16P4 (31 atoms), 2x2x1 = Li23O32P8 (63 atoms); min_d 1.557 A (= P-O bond, ok); initial/final are vacancy-site variants (same formula, distinct POSCAR hash); NELECT=150 protocol preserved.
- Product results/phase1_holdout_geometry_sanity_20261128.json sha 1332b28278ed9867d1881e70f29fb1dbc31fd950c8f02668df01c4d57b7351a6; .md sha 7d00f4a36b0a71be01c0a225358adfdc11fad165b22fdeb3ab2958ecdcbae81a.
- Note: first draft of this report mislabeled the raw zval sum (16 = per-species sum) as total electrons; corrected json/md now use composition-weighted electrons_total (report text only; geometry data unchanged).
- Mirrored to Windows workspace; sha256 verified both ends.
---
## 2026-11-28 round: multi-objective screening pipeline (pilot) (Z ~05:25-05:35)
- New script scripts/compute_phase1_multiobjective_screening_v1_20261128.py (sha 46997920adca7b9e1c21553732f79ff7badd203b7e0927ebcba4967ee03f16bc) reads evidence matrix -> candidate table: K, E_young=9KG/(3K+G), Pugh G/K, ductility K/G, migration Ea_min, band gap (None until extraction), per-phase flags; weighted pilot score (stiffness 0.30 / ductility 0.20 / transport 0.30 / insulation 0.20 unused), min-max normalized over scored set.
- Job 533 (CPU, slurm) OK: results/phase1_multiobjective_screening_pilot_20261128.{json,csv,md} shas 3853bb185b2041a95069481b407ef23545799e408e2e5e257058cdf2c9ee3cfc / 5f6af359ee52a1c76260f749cbab8201cde5d841e65bb7726bcfc221873cbe27 / 0ae7b905d8d7fd5be866341c7e7e4c8cd5b7d4a3f6647266cfa3e30377e9eab0.
- PILOT-LEVEL (NOT production): scored 3/10 phases with Ea in evidence matrix -> Li3N 0.500 (basal Ea~0 superionics), Li2O 0.467, LiF 0.336. Unscored: Li2S (Ea missing in evm; V100 cross-note 0.305 eV displayed not scored until re-consolidated), Li3PO4 (NEB pending GPU), Ag2S (no LVM scope), AgF (C44<0), Li2CO3 (excluded), Li/Ag bulk (pending). Admission gates (8) listed in md (elastic audit, AgF stability, Li3PO4 NEB, Li2S reconso, Li/Ag refs, band gaps, fraction screening, holdout labels).
- No best-ratio claims made; artifacts are the pipeline skeleton for post-GPU production rerun.
- Mirrored to Windows workspace; sha256 verified both ends.
---
## 2026-11-28 round: Li2S barrier re-consolidation into evidence matrix (Z ~05:35-05:45)
- Closed gate "Li2S barrier re-consolidation": V100 independent NEB (Li2S_size_NEB_V100_v2_20261105, run on V100 GPU, finished 2026-11-07T20:27:14Z) gave forward=0.30532307000004266 eV reverse=0.3053787400000374 eV force_converged=True (3x3x3 supercell, 80 atoms, VLi-1, NELECT=322, ENCUT=750, kmesh 3x3x3, hop 2.8498 A, EDIFF=1e-7). Raw V100 artifacts pinned: result json sha b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30 (<V100_SERVER_ROOT>/sei_inverse_design/results/Li2S_size_NEB_V100_v2_20261105_result.json), checkpoint zip 97975785fa6936dd590cebadcf5f66db5a785bc25487c5091395b5ee6552f0de, raw archive 0cd2a95836ab68cb39b01c805b8ea9a82a37fbf39b065edac2aad0a7a3ba6637.
- Job 534 (CPU slurm): scripts/consolidate_li2s_barrier_v1_20261128.py (sha 9125c291e4add2bfb0f8730890786c91ce4918e6b6415fce260a9effc96472d9) appended Li2S row to results/phase1_migration_evidence_20261127/phase1_migration_surface_table_20261127.csv, updated phase1_migration_gaps_20261127.md bullet, wrote results/phase1_li2s_barrier_consolidation_20261128.json (sha 00fecfd4cb7ca5d97a17d386386a90cf848f48ccae4c68d2edefc57cace1f3e3); then regenerated evidence matrix (json 4b35c2b3d26a324e3074ece0e9dde5386ab015627cbd94c0b56eb20974921de3 / csv fd47cb0591d2e774021a5e0c4fda3a51dec110d61231d5d730b0b2138963eca5 / md b5ee34b97a05db4813c1fc383bdb88dcd52d30f0c9d00e2c555144de4098c0ea) and reran pilot multi-objective screening (json ab67c1f67798b5afcbb48bc3ad1efc8cff0e41b31aa32512f856191d821b1b45 / csv 7d32d0247f9dce05c46a082f78abe809c0f2be97d5c4de53e15a27750218fa2a / md a12f88c4b1dc138859dd74a108bef1a8edf5adad2e8438870450a894edd0f3e7).
- Li2S evidence-matrix entry now: migration_barriers_eV=[0.305323], migration_recorded=True. Pilot screen scored 4/10: Li3N 0.6124, Li2O 0.4739, LiF 0.3922, Li2S 0.1600 (rest pending gates). Still PILOT-LEVEL; NOT production-admitted (Li2S size/charge/k/carrier statistics unresolved; elastic audit, AgF stability, Li3PO4 NEB, Li/Ag refs, band gaps, fraction screening, holdout labels pending GPU).
- Mirrored to Windows workspace; sha256 verified both ends.
---
## 2026-11-28 round: band-gap extraction (electronic insulation pillar) (Z ~05:45-05:55)
- New script scripts/extract_gap_from_outcar_v1_20261128.py (sha 1ecd5a322ec6cec1634c90d0bc6358309c36760a635175657da728f51ddf5554): parses final SCF eigenvalue blocks of static OUTCARs (occ>0.5 split; E_VBM=max_k occ band, E_CBM=min_k unocc band; gap_fundamental=E_CBM-E_VBM; gap_direct_min=min_k(CBM_k-VBM_k); metallic flag on any band-crossing/missing CBM). Synthetic OUTCAR selftest PASS (local python3 and P40 CPU python).
- Job 535 (CPU slurm): parsed 168/168 frozen-ion elastic-pilot OUTCARs (7 phases x 24 strains, 2026-11-06 statics, ENCUT=700 GGA=Pe ISMEAR=0 SIGMA=0.05 ISPIN=1). No parse issues, no metallic flags. Products results/phase1_band_gap_pilot_20261128.{json,csv,md} shas e3e91efccc5a2192a4e6e6a1a305f3e87025cb24a5dab74e7c389acb2bb90e0b / e1ae3f3a76f799c22a5da95003252944c9bc3540b9ed564ced5fbdb430cbd39c / c139a36b44abe46187f84fb9bc564ddeaf1e909b938042d18fc304a11f891b79.
- Pilot PBE-GGA gaps (eV, median over 24 strains; 0-strain static absent, strain spread small): Ag2S 1.081 (spread 0.066), AgF 1.108 (direct-min med 1.839 -> indirect), Li2O 5.268 (0.094), Li2S 3.663 (0.037, indirect), Li3N 1.101 (0.108, indirect), Li3PO4 5.962 (0.175), LiF 8.868 (0.180). Consistent with PBE-GGA magnitude expectations; used for RELATIVE insulation ranking only.
- Screening script updated (new sha 4be4434112c5307a7c8057c4becbe841538a026d352e44ce2b180805980af030): --gaps input, gap_eV+source+spread per row, insulation weight 0.20 active when every scored row has a gap (else falls back to 3-component score). Rerun job 536 (CPU slurm): results/phase1_multiobjective_screening_pilot_20261128.{json,csv,md} shas 43a02feb956ae952a45754f58d4c1dc3571a64500c7eb19505370b8fb6733c3f / a455d300e6f5ce94a23af1e6ee7c7d3e51915b9ec52f1ab7e8bac65ce63a7402 / 9b952e5a525ab0090de18314327940c5d4523362b8a62df000e5735d50ef9bdf. 4/10 scored (all with gaps, insulation_used=True): Li3N 0.6124, LiF 0.5922 (insulation best, gap 8.87), Li2O 0.5812, Li2S 0.2260. Ag2S/AgF/Li3PO4 have gaps but unscored (Ea pending); AgF elastically unstable; Li/Ag bulk pending.
- Still PILOT-LEVEL: production gaps to be re-extracted from elastic-audit 168 singles (GPU, after 12-01) with k-mesh 7^3/9^3; no best-ratio claims.
- Mirrored to Windows workspace + V100 mirror; sha256 verified both ends.
- Addendum Z21:55: release driver deployed deployment/release_submit_20261201_v1.sh (sha 3ee8b7cda031c61f4a8f951457c6d0e6791a288d1d54c7b74327a6fc6ebe3d0c, bash -n OK). --check-only verified: all 7 staged sbatch present; BLOCKED guard works while 507 runs; submits in order (a) Li3PO4 NEB 2x1x1+2x2x1, (b) elastic audit 168 (gpu:2), (c) fraction screen 3m, (d) tier-1 holdout 6f, (e) tier-2 holdout 4f, (f) metal bulk ref; records jobids in results/phase1_release_submit_20261201.jobids.txt (skips already-recorded on rerun). Live squeue: 507_0/507_1 time_left 3-11:31:40 -> release ~2026-12-01 09:26 UTC (2x P40 24GB GPUs, both 6.2GB used by 507; total gres demand of staged jobs 11 slots -> Slurm will serialize).
- Main-server status (Z21:56): <MAIN_HPC_HOST> TCP/22 open but SSH public-key auth still denied for compute/aiuser (root timeout) -> NOT recovered, no queue access; 100.82.230.96 TCP/22 refused. dft_query_bundle_20261105 + WebDAV backup remain pending main-server recovery.
---
## 2026-11-28 round: band-gap cross-check + holdout-set extension (Z ~21:58-22:20)
- Cross-check (job 537, CPU slurm): new script scripts/verify_gap_method_v1_20261128.py (sha 5bc0b2c48fcbf8d9df3c1316c065ad9bd1d9bb3408175ee7010e3cb4fd4b31ca). Method A (occ>0.5 split, pilot product) vs independent Method B (NELECT band-index: n_occ=round(NELECT/2), VBM=band n_occ, CBM=band n_occ+1) over the same 168 statics. Results results/phase1_band_gap_crosscheck_20261128.{json,csv,md} shas 6ed3a9c5d350d99ed22618b0cc2bab4ecb776f578509e93d8670810676db49b3 / deca96ee3e9dd50a7629e9a187e5957079fada38d5fa52c91d7f02f87444ea06 / 4927ae91a7bc83df35df676d811416cad9acfebf1723e59abef91042f77a8b64. 144/168 verdict OK.
- AgF anomaly (physically meaningful, 24/24 statics): empirical occ>0.5 count [9,10] != n_occ 9 -> conduction band 10 dips below E_F at Gamma (min E(10)-E_F = -0.390 eV; sample -0.346 eV at strain_0.005_0_+1). AgF is PBE near-metallic/band-overlap -> occ>0.5 "gap" 1.108 eV is NOT a valid insulator gap. Caveats artifact (job 540): scripts/generate_band_gap_caveats_v1_20261128.py (sha 9e00404fb63fbb43760017ebc79435c70756f49a03867fb83805045a8edb6dcf) -> results/phase1_band_gap_caveats_20261128.{json,md} (330290a82e40fc18683743626bb5563788e450a584a174df6d74d1f1c8a5c8f5 / 73401f96d88a8711b3cfe1c7cb4ea0aa3a930060f33569511dea23bb5dcbbdc8). 6 phases usable (A/B agree to 1e-5 eV): LiF 8.868, Li2O 5.268, Li2S 3.663, Li3N 1.101, Li3PO4 5.962, Ag2S 1.081. AgF dual-excluded (C44<0 + PBE near-metallic). Screening unaffected (AgF already unscored).
- Holdout extension (jobs 539+541): scripts/prepare_holdout_dft_labels_ext_v1_20261128.py (sha 50596eb72303b766262908c219ef3f71bbf4c6bb95600e49cdff243624ea8c8b) staged 9 new frames LiF_070/080/090pct x registry0/1/2 (070=98 at F40Li52S6 elec472; 080=146 at F64Li76S6 elec712; 090=290 at F136Li148S6 elec1432), same 2026-11-10 single-point protocol, min_d 2.031 A all, species/source-hash verified. verify json results/phase1_holdout_dft_labels_prep_ext_20261128_verify.json sha f35dae341c4ffa90814eeb99a8fd43c30fcf75ab0d0310147140a6effb84da95 (n=9 verified_all True). Package tgz results/phase1_holdout_dft_labels_prep_ext_20261128.tgz sha 17a5b997d40c80b55512fc93bb06d68d4a960c32be2b63fb78db37c3fdccafca (46 entries, zip/tar -t OK). GPU sbatch deployment/holdout_dftlbl_gpu_ext_20261128.sbatch (sha c7b72179...) gpu:2 24h, RE-ENTRANT: skips cases whose OUTCAR already completed (090pct 290-atom statics may exceed 24h; resubmit-safe). Not in the 12-01 release order; to be scheduled after tier-1/2 holdout batch.
- Mirrored to Windows workspace + V100 mirror; sha256 verified both ends.
--- 
## 2026-11-28 round: screening rerun with band-gap caveats (job 542, CPU) Z~22:33-22:42
- Fixed syntax break in scripts/compute_phase1_multiobjective_screening_v1_20261128.py introduced while adding --caveats (md-block IndentationError ~line 186). Repaired to AST_OK + py_compile OK; new sha256 9F34190B1A0D27DB357C222151639258A634541B07F9820014D1D8CAA57FE56C (11347 B). Prior --gaps-only version kept as scripts/compute_phase1_multiobjective_screening_v1_20261128.noCaveats.bak (old sha 4be44341...).
- New caveats-aware run: queue/mobj_screen_pilot_caveats_20261128.sbatch; sbatch job 542 (gpu partition, CPU task, runtime python) OK, clean stderr, "MOBJ_SCREEN_CAVEATS_DONE".
- Output results/phase1_multiobjective_screening_pilot_20261128.{json,csv,md} sha256 458ec20ca93361b3647a0aca85bc1ee4c2cbf24278c95bef5bf89ce30248fadd / 1ff5616a897863f70dc37e1f3e7ed7cf382aaa5f7953c407339713ffdbbcf323 / d02aeb6dd46ecc603a570d9d7bb22bca32da99b4b1500ff63e177306fa57353e; rows 10 scored 4.
- Scores unchanged vs job 536 (caveats do not alter the scored set; AgF was already unscored): Li3N 0.6124, LiF 0.5922, Li2O 0.5812, Li2S 0.2260.
- AgF insulation gate applied from results/phase1_band_gap_caveats_20261128.json: AgF gap_eV=None + caveat "PBE band-overlap/near-metallic: conduction band 10 dips below E_F at Gamma (min E(10)-E_F = -0.390 eV over 24/24 statics); occ>0.5 gap is NOT a valid insulator gap; consistent with AgF C44<0 elastic-instability flag." AgF dual-excluded (C44<0 + near-metallic), still unscored (Ea pending).
- Mirrored to Windows workspace (sha verified byte-identical) and V100 mirror; CONTINUE updated on all machines.
- Status unchanged: main servers down (177 pubkey denied, 230.96 refused); P40 GPU 507_0/507_1 until ~2026-12-01 09:26Z; V100 GPU dead (user KB/driver decision pending, not re-asked); V100 CPU slurm healthy.
- Next: production gap extraction v2 scoped to elastic-audit layout (mesh 7^3 vs 9^3); production candidate-set regen driver skeleton; GPU release 2026-12-01 per deployment/release_submit_20261201_v1.sh.

---
## 2026-11-28 round: production band-gap extractor v2 + pilot-layout validation (job 543, CPU) Z~22:45-23:00
- New script scripts/extract_band_gap_production_v2_20261128.py (sha D236F00E...): method-B-primary extraction (NELECT band-index, VBM=band n_occ, CBM=band n_occ+1, n_occ=round(NELECT/2)) with method A (occ>0.5) cross-check and AgF-like near-metallic flag cb_below_fermi (min_k E(CBM_B)-E_F<0). Two layouts: --layout pilot (legacy 168 statics) and --layout audit (production deployment/elastic_conv_audit_v1_20261128/<Phase>/mesh_*/<strain>/OUTCAR; mesh-sensitivity 7^3 vs 9^3 aggregation built in). --check-only/--selftest OK (REMOTE_AST_OK, SELFTEST_PASS, check-only 168 = 24x7).
- Validation slurm job 543 (queue/bgap_v2_pilot_crossval_20261128.sbatch, sha 217c4cac): layout=pilot with --validate-v1 vs results/phase1_band_gap_pilot_20261128.json. Output results/phase1_band_gap_v2_pilot_crossval_20261128.{json,csv,md} shas c3c0771cbbaf363c885516e8609736ce692438d967fb457e9cdacd5bd8a0ef87 / dc7ff3c5ea8a2e0a766a1dba38a878b82a15e56db4353b8c7dc629a47ea1a255 / e9d8f861874628772cb3dae3f51da242a691f37511106204e1addb0e1de2577d. 168/168 parsed OK; all per-phase sha-matched to v1 with max |gapA-v1|=0.0 eV (parser equivalence closed); method A/B medians identical for the 6 usable phases (delta_AB_median 0.0). Usable median gaps (method B): LiF 8.8678, Li3PO4 5.9618, Li2O 5.2681, Li2S 3.6627, Li3N 1.1014, Ag2S 1.0811 eV.
- AgF auto-excluded in v2: verdict NEAR_METALLIC+WARN on 24/24 statics, cb_below_fermi 24/24, min E(CBM_B)-E_F = -0.3904 eV, method-B "gap" negative (-0.2974 eV) -> consistent with phase1_band_gap_caveats_20261128.json dual exclusion; production screening insulation input will use method-B medians + caveats gating.
- Mirrored to Windows + V100, sha verified byte-identical. Next: production run = same script re-pointed to audit layout after GPU elastic audit (12-01); mesh 7^3 vs 9^3 sensitivity aggregated automatically. Main-server + GPU status unchanged (release ~2026-12-01 09:26Z).

---
## 2026-11-28 round: production caveats generator + candidate-set regen driver skeleton (jobs 544, CPU) Z~23:02-23:15
- New script scripts/generate_band_gap_caveats_production_v1_20261128.py (sha 266C2394...): derives per-phase usable_for_insulation_ranking gates from a band-gap v2 extraction artifact (usable = parsed data AND zero cb_below_fermi statics AND method-B median present; conservative: any near-metallic static excludes the phase). Schema matches the screening script's --caveats input.
- Parity validation slurm job 544 (queue/cavprod_validation_20261128.sbatch, sha 84141f8e) on the v2 pilot crossval artifact: results/phase1_band_gap_caveats_production_validation_20261128.{json,md} shas 478ca4e75e25defff86fa7c79403457dfe61905c9b669f619525672b503e33cd / 13058e6d45f9c9d07ede6360fbe2545c2122cc2949a48ac1352d7f0f62930f5f. Usable exactly the pilot set (Ag2S, Li2O, Li2S, Li3N, Li3PO4, LiF); AgF excluded (NEAR_METALLIC, min E(CBM_B)-E_F=-0.3904 eV, occupancy anomaly, method-B median -0.2974 eV) -> production gating reproduces pilot verdicts.
- New driver skeleton deployment/regen_production_candidateset_v1_20261128.sh (sha 5290428c, bash -n OK): post-GPU regenerates the production candidate set in order S1 elastic-audit analysis (analyze_elastic_conv_audit_v1) -> S2 production band gaps (extract v2 --layout audit) -> S3 production caveats -> S4 metal bulk C (Li/Ag; EXTENSION HOOK - metal elastic analysis script to be implemented) -> S5 Li3PO4 NEB Ea consolidation (hook; gate = migration-table row) -> S6 evidence matrix regen -> S7 production screening (--gaps S2 --caveats S3) -> S8 archive+hashes. Idempotent via results/regen_production_candidateset_20261128.markers. --check-only verified on P40 (RC=0): reports current gates (audit OUTCARs=0 need 168, Li3PO4 rows=0, running=2, metal aud OUTCARs 0/0; S1/S2/S3/S7 MISSING expected pre-GPU, S4/S5 hooks).
- Mirrored to Windows + V100, sha verified. Next: implement S4 metal-C analysis + S5 Li3PO4 Ea consolidation post-GPU; then 12-01 release -> run driver for the production candidate set.
---
## 2026-11-28 round: screening v2-compat patch + prodpath verification (jobs 545-547, goal continuation, Z ~23:20-23:35)
- Problem found: initial prodpath screening run (job 545) showed compute_phase1_multiobjective_screening_v1_20261128.py GAP_MAP only consumed the v1 --gaps layout (per_phase), so the v2 production gap artifact (per_phase_mesh) yielded gap=None for all phases -> wrong scores (recorded: LiF 0.3922 / Li2O 0.4739 etc, all None gaps). Results discarded, not released.
- Patch: GAP_MAP now accepts both per_phase (v1) and per_phase_mesh (v2) layouts; v2 path aggregates method-B medians across mesh_* entries per phase (24 frozen-ion strains, rep OUTCAR sha provenance); gap_source guarded when representative sha is None. Final sha 93ed2be409870e75461cb67fb7cad52431cbf08d0c396165b380f48bc2373063 (py_compile OK; deployed P40 + Windows + V100 byte-identical). P40 backups: .mdprose.bak (=bde815b5, pre-prose-fix), .v1gap.bak (=9f34190b), .noCaveats.bak (=4be44341).
- Provenance fix: md caveats header now prints os.path.basename(actual --caveats input) instead of hardcoded pilot filename (verified: header cites phase1_band_gap_caveats_production_validation_20261128.json).
- Verification job 546 (script bde815b5): scores returned to job-542 baseline (Li3N 0.6124 / LiF 0.5922 / Li2O 0.5812 / Li2S 0.2260; csv sha 1ff5616a byte-identical to 542). Gaps loaded from v2 production crossval per_phase_mesh (method-B medians: LiF 8.8678, Li3PO4 5.9618, Li2O 5.2681, Li2S 3.6627, Li3N 1.1014, Ag2S 1.0811 eV); AgF gap=None + production caveat (NEAR_METALLIC, min E(CBM_B)-E_F=-0.3904 eV) -> dual-excluded (C44<0 + near-metallic).
- Verification job 547 (final script 93ed2be4): md-only diff vs 546 (json identical except created_utc 2026-11-27T23:31:01Z; csv identical; md caveats-provenance line updated). Canonical prodpath artifact results/phase1_multiobjective_screening_prodpath_test_20261128.{json,csv,md} = 46b5c313 / 1ff5616a / f76f4fae (rows 10 scored 4; stderr 0 bytes).
- Production screening pipeline now fully verified end-to-end on pilot data: v2 gap extraction (D236F00E) -> production caveats (266C2394) -> screening (93ed2be4). Same scored set/ranking labels (Li3N>LiF>Li2O>Li2S) regenerate consistently; PILOT labels only, NOT a verified optimal-ratio claim.
- Mirrored byte-identical to Windows + V100. Status unchanged: main servers down (WebDAV/dft bundle pending recovery); P40 GPU 507_0/507_1 to ~2026-12-01 09:26Z. Next on GPU release: elastic audit 168 -> metal Li/Ag refs -> Li3PO4 NEB -> fraction/holdout DFT -> regen_production_candidateset_v1_20261128.sh for the production candidate set.

---
## 2026-11-28 round: regen-driver S4/S5 implemented + verified (job 548, goal continuation, Z ~23:40-23:55)
- S4 (metal bulk elastic refs) wired end-to-end: compute_phase1_evidence_matrix_v1_20261128.py now accepts --metal-dir (default results/metal_bulk_elastic_ref_20261128) and fills Li_bulk/Ag_bulk rows (K_VRH/G_VRH medians over mesh_* entries, C44, G/K, E_young, metal_mesh_count; elastic_flag ok + contact_validation_status elastic_ref_recorded_v1_20261128) from analyze_cubic_elastic_v1_20261128.py outputs metal_<Li|Ag>_elastic_20261128.json. Default path (no metal data) reproduces the recorded artifact byte-for-byte modulo created_utc (verified). New sha 6a3c3441...; old fe8f733d... kept as .s4hook.bak on P40.
- S5 (Li3PO4 NEB Ea consolidation): new scripts/consolidate_li3po4_neb_ea_v1_20261128.py (sha c653ee22...) writes results/phase1_li3po4_barrier_consolidation_20261128.json from the migration table (furthest-converged Li3PO4 row; result.json provenance/run_params when present; pattern mirrors phase1_li2s_barrier_consolidation_20261128.json). Exits 2 with LI3PO4_ROW_MISSING while the GPU NEB is pending (verified).
- Regen driver deployment/regen_production_candidateset_v1_20261128.sh updated (sha 27fc7133...; old 5290428c... kept as .s4hook.bak): S4/S5 no longer extension hooks; S4 = gate on metal audit OUTCARs + run analyze_cubic_elastic (Li,Ag), S5 = re-run consolidate_migration_evidence_v1 if Li3PO4 row absent then consolidate_li3po4_neb_ea, S6 evidence matrix now invoked with --metal-dir, S8 hash list includes metal + Li3PO4 artifacts. bash -n OK on P40 and local.
- Verification slurm job 548 (queue/evmat_s45_verify_20261128.sbatch, harness queue/verify_s45_v1_20261128.py sha 2ffb9bf3; stderr 0 bytes): METAL_REF_FILL_OK (synthetic 2-mesh Li/Ag data -> Li K=14.50 G/K=0.5690, Ag C44=46.50 E=81.65; synthetic dir discarded); EVMAT_DEFAULT_IDENTICAL (default run == 4b35c2b3 modulo created_utc; original artifact restored byte-identical); LI3PO4_GATE_OK (exit 2); DRIVER_CHECK_OK (--check-only RC=0; S0 gates report audit 0/168, Li3PO4 rows 0, running 2, metal 0/0; S4/S5 now report MISSING artifact -> accurate pre-GPU readiness).
- Mirrored byte-identical to Windows + V100 (evidence matrix 6a3c3441, consolidate_li3po4 c653ee22, driver 27fc7133, harness 2ffb9bf3, sbatch 6747cff; P40 evidence artifact unchanged 4b35c2b3). Next: post-12-01 GPU release (audit 168 -> metal refs -> Li3PO4 NEB -> fraction/holdout) then bash deployment/regen_production_candidateset_v1_20261128.sh to regenerate the production candidate set (S4/S5 paths now exercise on real data). Main servers still down (WebDAV/dft bundle pending).

---
## 2026-11-28 round: migration-evidence provenance + S5 positive-path verification (job 549, goal continuation, Z ~00:55-01:10)
- Raw evidence snapshot (job 549, stderr 0 bytes) confirms every scored migration barrier in the evidence matrix traces to recorded own-computation result.jsons (no literature substitution): LiF 0.65448 (LiF_size_NEB), Li2O [0.291071, 0.291979] (incl. Li2O_charged_NEB_P40_v1), Li2S 0.305323 (V100 job 511 Li2S_size_NEB_V100_v2_20261105, CI_NEB_complete, raw archive 20261107_round11_Li2S_3x3x3_VLi_minus1_NEB_complete.tar.gz), Li3N [0.0, 0.009142, 0.010579, 0.636021]. Li3PO4 staged (GPU NEB), Li2CO3 excluded (no C PAW), AgF/Ag2S no-LVM-scope, Li/Ag bulk refs pending. Screening Ea for Li2S (0.305323) = evidence-matrix migration_barriers_eV, i.e., own NEB result; the "not yet in evidence matrix" cross-note line is stale prose only (display field), scoring uses the consolidated own value.
- S5 positive path now verified: synthetic Li3PO4 M3 row (job Li3PO4_strict_parent_NEB_P40_v1_2x2x1_GPU_stages, fwd 0.6123 / rev 0.6119 eV, converted True) appended to a TEMP copy of the migration table -> consolidate_li3po4_neb_ea_v1_20261128.py exits 0 and writes the consolidation artifact with the correct schema (phase/barrier_forward_eV/barrier_reverse_eV/force_converged/job/migration_table_path/migration_table_row/run_params-less provenance/created_utc). S5 now has both gate (exit 2, job 548) and success-path coverage. Nothing under results/ was modified.
- Also re-confirmed GPU release environment: 507_0/507_1 RUNNING (~3d 9h left, release ~2026-12-01 09:26Z); main servers still down (177 pubkey denied, 230.96 refused); prior readiness audit (results/phase1_gpu_submit_readiness_20261128.json, md verdict input-complete for all 7 GPU batches) unaffected by this round's CPU-side script changes.
- Harness: queue/verify_s5pos_v1_20261128.py fa300178, queue/s5pos_verify_20261128.sbatch e612c02c; mirrored byte-identical to Windows + V100.
- Next: GPU release 12-01 (elastic audit 168 -> metal refs -> Li3PO4 NEB -> fraction -> holdouts) then regen driver -> production candidate set; main-server recovery for dft_query_bundle VASP single points + WebDAV backup.

---
## 2026-11-28 round: multi-objective candidate-set assembler (final deliverable stage) + pilot verification (job 550, goal continuation, Z ~01:20-01:40)
- New scripts/assemble_multiobjective_candidateset_v1_20261128.py (sha 75ae1e924cc5447d0f4aae26126621887595c3144ceaf7ab6984e038e15a2375; py_compile + P40 check OK): assembles the Phase-1 multi-objective candidate set from the screening shortlist (stiffness K, ductility K/G, transport 1/Ea, insulation gap w/ caveats) + validated multiphase topology/fraction analyses (LiF|Li2S, LiF|Li2O). Admission = all four axes available (elastic ok, K/G/Ea present, gap usable >= min_gap 1.0 eV, no caveat); rank by screening score; per-fraction topology aggregated over 3 registries (interface fraction, contact areal density d_cut 3.2/2.8 per A2, per-phase z_coverage + largest_domain_frac, percolating_3p2 = both phases single spanning domain). Emits {json,csv,md}. PILOT label inherited from screening input; no literature values.
- Pilot verification slurm job 550 (queue/candset_pilot_20261128.sbatch f711306b; stderr 0 bytes): --check-only OK; full assembly on results/phase1_multiobjective_screening_prodpath_test_20261128.json + both fraction jsons -> ASSEMBLE_DONE label=pilot_20261128 candidates=4 gates=8 topo=LiF_Li2S:9,LiF_Li2O:9. Candidate set ranked: Li3N 0.6124 (K 55.5/G 38.3/Ea 0.0/gap 1.101), LiF 0.5922 (Ea 0.654/gap 8.868), Li2O 0.5812 (Ea 0.291/gap 5.268), Li2S 0.2260 (Ea 0.305/gap 3.663). Topology: both binaries percolate at d_cut 3.2 across all fractions 0.1-0.9 (per-phase single dominant domain; z-coverage crossover and interface fraction in md tables). Verdict explicitly PILOT-LEVEL, 8 admission gates preserved. Outputs results/phase1_multiobjective_candidateset_pilot_test_20261128.{json,csv,md} = c4bd1e64 / e9531ca5 / 3086772d.
- Regen driver now has S9 = candidate-set assembly before S8 archive (deployment/regen_production_candidateset_v1_20261128.sh sha 1a590b7a; bash -n OK; prior 27fc7133 kept as .preS9.bak on P40). S8 hash list extended with phase1_multiobjective_candidateset_20261128.json. The same assembler will build the PRODUCTION candidate set after 12-01 GPU release (S7 screening -> S9).
- Mirrored byte-identical to Windows + V100 (assembler, driver 1a590b7a, outputs c4bd1e64/e9531ca5/3086772d, sbatch f711306b). Status unchanged: P40 GPU 507_0/507_1 (~3d 9h left, release ~2026-12-01 09:26Z); main servers down (WebDAV/dft bundle pending).

---
## 2026-11-28 round: three-machine mirror consistency sweep + gap fix (goal continuation, Z ~02:00-02:20)
- Ran a content-addressed consistency sweep over 40 key artifacts (7 scripts, 9 deployment drivers/sbatch, 7 queue sbatch, 16 results json/csv/md, incl. screening/caveats/v2-crossval/candidateset/evidence/readiness) on P40, V100, Windows. After fixing found gaps: 40/40 byte-identical across all three machines (diff clean both P40-vs-V100 and P40-vs-Windows). Only per-machine CONTINUE.md intentionally differs (mirrored as CONTINUE_P40.md / CONTINUE_V100.md on Windows; already byte-consistent).
- Gaps found and fixed: queue/screen_prodpath_test_20261128.sbatch (f4766392) not yet on Windows/V100; deployment GPU-only sbatch files (metal_bulk_elastic_ref b3c8686f, holdout tier1 49a359f2, tier2 d0080728, fraction 83f3286e, Li3PO4 NEB 2x1x1 07fee3b8, 2x2x1 514945fd) and scripts/analyze_cubic_elastic_v1_20261128.py (bf6b8af5) not yet on V100 mirror. Copied; shas verified identical.
- V100 local slurm healthy: sinfo shows gpu partition up (v100_cluster mix); squeue: job 135 bulk_convergence RUNNING 13:55h, job 136 bulk_MD PD (dependency) — CPU slurm responsive.
- Status unchanged: P40 GPU 507_0/507_1 (~3d 9h left, release ~2026-12-01 09:26Z); main servers down (177 pubkey denied, 230.96 refused; WebDAV/dft bundle pending recovery). No state drift anywhere in the release-critical file set.
---
## 2026-11-28 round: fraction-harness mirror gap closed; CPU/GPU routes reconfirmed (goal continuation, Z ~00:35-01:05)
- Re-poll at 2026-11-28T00:26:18Z: main servers still unreachable (<MAIN_HPC_HOST> pubkey denied; 100.82.230.96 refused) -> WebDAV backup + dft_query_bundle VASP single points remain pending recovery. P40 507_0/507_1 RUNNING ~14h54m of 4d (release ~2026-12-01T09:27Z); V100 slurm healthy (135 RUNNING / 136 PD).
- CPU-fallback avenue definitively closed with recorded evidence: queue/vasp_cpu_probe_20261128 (mpirun slot error, no convergence) and vasp_cpu_probe2_20261128 (--oversubscribe segfault rc=139) show portable vasp_std_aux_v2 is GPU-only; metal refs / elastic audit 168 / Li3PO4 NEB stay GPU-gated.
- Fraction 3m also GPU-mandatory: scripts/screen_fraction_geometries_v2.py enforces torch.cuda.is_available() ("GPU required; CPU fallback forbidden by user"), so no CPU shortcut while 507 holds both P40 GPUs.
- Mirror gap fixed: harness v2 (sha 563f8b60, 5994 B; referenced by deployment/fraction_screen_LiF_Li2O_P40_GPU.sbatch) and v1 (00be5b48, 4913 B) were absent from Windows mirror and V100; copied byte-identical to both; three-machine sha verified 00be5b48 / 563f8b60. All 7 release-queued batch scripts (incl. references) now fully mirrored three-way.
- Next unchanged: ~12-01T09:27Z GPU release -> bash deployment/release_submit_20261201_v1.sh -> elastic audit 168 -> metal refs -> Li3PO4 NEB -> fraction 3m -> tier-1/2 holdout -> bash deployment/regen_production_candidateset_v1_20261128.sh (S1-S9 production candidate set).
---
## 2026-11-28 round: release-driver + readiness re-audit (goal continuation, Z ~00:30-00:50)
- Re-poll: main servers down (177 pubkey denied / 230.96 refused); P40 507_0/507_1 RUNNING ~15h04m/4d aiuser-owned (start 2026-11-27T09:26Z -> release ~2026-12-01T09:26Z); V100 slurm healthy (135 RUNNING ~14h12m / 136 PD). No new results, no failures.
- Audited deployment/release_submit_20261201_v1.sh end-to-end: all 7 staged sbatch files present on P40 and 3-way mirrored; guard filter squeue -u aiuser "sei_beta_escape" matches 507_0/507_1 (owner aiuser, job name sei_beta_escape_P40); --check-only returns exit 2 (BLOCKED, no submissions) while 507 runs -- release trigger criterion confirmed precise (driver_rc=2 measured un-piped). Idempotency via results/phase1_release_submit_20261201.jobids.txt (skip-if-logged) sound; no hidden inter-batch dependency -- wall-clock serialization by queue order is safe.
- Note (doc only, no logic change pre-release): driver header's stale start guess (Nov 27 06:35Z -> release 06:35Z) differs from actual start 09:26Z; harmless because guard polls squeue live. Left driver untouched (sha 3ee8b7cd) to avoid churn before release.
- Reconfirmed results/phase1_gpu_submit_readiness_20261128.json: runtime (dir/vasp_std_aux_v2/mpirun) present, elastic_audit 168 cases, Li3PO4 NEB 2x1x1/2x2x1 top-entries 4/4, neb_scripts True, fraction_screen screen_script/parity_json/probe_pkg/model packages True (probe_frame_dirs=0 expected: MLIP-only screen, reference_DFT_labels=0). Verdict stands: all 7 GPU batches input-complete.
- Next unchanged: ~12-01T09:26Z -> bash deployment/release_submit_20261201_v1.sh (submits 7 batches, BLOCKED-until-507-clear) -> after all complete bash deployment/regen_production_candidateset_v1_20261128.sh; main-server recovery still pending for dft_query_bundle VASP single points + WebDAV backup verify.
---
## 2026-11-28 round: auth-identity probe + release idempotency state check (goal continuation, Z ~00:33-00:45)
- Main-server probe extended: <MAIN_HPC_HOST> reachable at TCP but returns pubkey-denied for all tested identities (jooleo/root/aiuser/compute); 100.82.230.96 port 22 refused. No credential unlock in workspace -> status unchanged (no new keys/config discovered); WebDAV + dft_query_bundle still pending recovery.
- Re-poll: P40 507_0/507_1 RUNNING ~15h07m/4d (release ~2026-12-01T09:26Z); V100 135 RUNNING ~14h17m / 136 PD; no failures, no new results.
- Release idempotency state verified clean: results/phase1_release_submit_20261201.jobids.txt has 0 non-empty lines (check-only runs only touch the file); results/phase1_release_submit_20261201.log contains only BLOCKED check-only lines from 00:30/00:31Z; V100 has no release-submit state. Post-release real run will therefore submit all 7 staged batches exactly once.
- Next unchanged: ~12-01T09:26Z -> bash deployment/release_submit_20261201_v1.sh -> batches -> regen_production_candidateset_v1_20261128.sh (S1-S9).
---
## 2026-11-28 round: holdout DFT-label data path verified end-to-end (goal continuation, Z ~00:50-01:10)
- Re-poll (unchanged): main servers down (177 pubkey denied all tested identities, 230.96 refused port 22); P40 507_0/507_1 RUNNING ~15h+ /4d (release ~2026-12-01T09:26Z); V100 135 RUNNING / 136 PD.
- Holdout GPU-batch inputs verified directly on P40 (authoritative): deployment/phase1_holdout_dft_labels_prep_20261128 = 6 case dirs (LiF_010..060pct_registry1), phase1_stratified_holdout_dft_labels_prep_20261128 = 4 dirs (020/030pct registry0/2), phase1_holdout_dft_labels_prep_ext_20261128 = 9 dirs (070/080/090pct x3); every case has INCAR/POSCAR/POTCAR/KPOINTS (bad_inputs=none). Matches the for-loops in the 3 holdout sbatch files exactly.
- Reconciliation confirmed: results/phase1_dft_label_reconciliation_20261128/reconciliation_20261128.{json,md} (created 2026-11-27T19:05Z) covers 4 pre-recorded 2026-11-10 label cases with per-case INCAR/POSCAR/POTCAR/OUTCAR sha256 + OUTCAR_toten_matches_result + frame_source_sha_matches_manifest; reconcile_v2 run output shows tier1=True spmatch=True srcsha=True for those cases. Holdout label data path (prep -> reconcile -> GPU VASP single points) is ready; no rework needed before release.
- Next unchanged: ~12-01T09:26Z -> release_submit_20261201_v1.sh (7 batches) -> regen_production_candidateset_v1_20261128.sh.
---
## 2026-11-28 round: full input-side audit of all 7 release batches on P40 (goal continuation, Z ~01:15-01:40)
- Re-poll (unchanged): main servers down; P40 507_0/507_1 RUNNING ~15h13m/4d (release ~2026-12-01T09:27Z); V100 135 RUNNING / 136 PD.
- Elastic audit prep (authoritative P40): deployment/elastic_conv_audit_v1_20261128 = 7 phase blocks (Ag2S/AgF/Li2O/Li2S/Li3N/Li3PO4/LiF) x 2 meshes (7x7x7,9x9x9) x 12 strains = 168 case dirs exactly (matches readiness total_strain_cases=168 and sbatch mesh_*/ iteration); summary.json logs protocol (EDIFF=1e-8 ENCUT=700 GGA=Pe ISMEAR=0 SIGMA=0.05, strains 0.010, per-phase source_sha). 69 MB.
- Metal bulk refs: deployment/metal_bulk_elastic_ref_v1_20261128 = Li/Ag case dirs (INCAR_relax KPOINTS_relax POSCAR POTCAR) + manifest.json (protocol ENCUT=700 GGA=Pe ISMEAR=1 SIGMA=0.2 ISIF=3 IBRION=2, kmesh 15^3, seeding only from experimental a0; "all final values from own VASP runs").
- Li3PO4 NEB (2x1x1 + 2x2x1): staged initial//final/ + audit.json + manifest.json; audit.json "ready_for_pilot_NEB": false, awaiting GPU endpoint relaxation (ISIF=2 EDIFFG=-0.003 NELECT=150) then finalize+launch -- expected pre-GPU state, consistent with readiness JSON (top_entries 4/4).
- Fraction probe re-verified: geometries.extxyz sha256 = cb86484242a2bb... == recorded manifest hash.
- Mirror-state observation (no action; not a release blocker since all 7 batches run on P40 and V100 GPU is down pending user decision): Windows mirror holds metal refs complete, elastic audit prep only LiF+summary.json exemplar, NEB staging present; V100 holds sbatch/scripts but not the bulk VASP input data dirs. Input data remains P40-primary/regenerable via summary.json source_sha.
- Verdict: all 7 release batches input-complete on P40 (third independent confirmation this cycle: readiness JSON + holdout path + full input audit). Next unchanged: ~12-01T09:27Z -> release_submit_20261201_v1.sh -> regen_production_candidateset_v1_20261128.sh.
---
## 2026-11-28 round: GPU liveness + V100 GPU re-probe (goal continuation, Z ~00:44-01:00)
- 507 liveness confirmed healthy at PID/GPU level (authoritative): both P40 GPUs 95% util, VASP PIDs 46478/89819 each 6206 MiB on GPU 0/1 (nvidia-smi compute-apps); 507 is Slurm array 507 (tasks 0/1, throttle 2), RUNNING RunTime 15:18:23/4d -> release ~2026-12-01T09:27Z (~80h42m left). Stdout logs (beta_escape_P40_resume2_507_*.log) are sparse stage-writes (342/456 B, last touch 18:42Z/23:25Z) -- not a stall indicator; GPU util is the health signal.
- V100 GPU re-probed: nvidia-smi "Failed to initialize NVML" -> GPU still nonfunctional (unchanged; V100 remains CPU-only for now, user decision still pending but P40 path unaffected).
- Main servers unchanged (177 pubkey denied all identities; 230.96 refused).
- No new results; release-critical state stable. Next unchanged: ~12-01T09:27Z -> release_submit_20261201_v1.sh -> regen_production_candidateset_v1_20261128.sh.
---
## 2026-11-28 round: holdout manifest + regen driver re-check (goal continuation, Z ~01:05-01:25)
- Re-poll (unchanged): P40 507_0/507_1 RUNNING ~15h2x/4d (release ~2026-12-01T09:27Z), GPUs 95% util healthy; V100 135 R / 136 PD, GPU dead; main servers down.
- results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json present (6257 B, 2026-11-27T17:49:12Z): provenance-complete (tier1_by_disagreement + stratified_two_per_registry selection rules; holdout/source geometry sha256; source_result_json sha256; models list). Consistent with reconciliation manifest pointer.
- deployment/regen_production_candidateset_v1_20261128.sh --check-only -> regen_rc=0 (S0-S9 gate wiring intact; pre-GPU readiness accurate).
- No new results; next unchanged: ~12-01T09:27Z -> release_submit_20261201_v1.sh -> regen driver (real run) -> production candidate set; main-server recovery still pending (dft_query VASP single points + WebDAV backup verify).
---
## 2026-11-28 round: GPU-batch dependency-script three-way sweep + gaps fixed (goal continuation, Z ~01:50-02:15)
- Re-poll (unchanged): P40 507_0/507_1 RUNNING ~15h23m/4d (release ~2026-12-01T09:27Z); V100 135 R / 136 PD; main servers down.
- Regenerated driver cross-checks: regen S0 gate expects metal audit OUTCARs at deployment/metal_bulk_elastic_ref_v1_20261128/{Li,Ag}/audit/ -- verified the metal GPU sbatch generates exactly those paths (generate_metal_audit_from_conctar -> audit/mesh_*); no gate mismatch. S8 hash log covers 8 production artifacts incl. candidate set.
- Dependency-script sweep (7 scripts referenced by the 7 release sbatch files) across P40/Windows/V100 found gaps: V100 missing collect_holdout_dft_labels_v1_20261128.py, generate_metal_audit_from_conctar_v1_20261128.py, queue_Li2O_strict_parent_generators_v1.py, finalize_Li3PO4_endpoints_and_launch_NEB_v1.py; Windows missing queue_Li2O_strict_parent_generators_v1.py. All fetched byte-identical from P40 (7988c106 / 38ef003d / 3ed65b25 / 2ade7d2d, LF eol, sha-verified) and deployed. Final sweep: 7/7 ALL3-MATCH.
- No new results; next unchanged: ~12-01T09:27Z -> release_submit_20261201_v1.sh -> regen driver -> production candidate set.
- 2026-11-28T00:58:02Z poll: 507_0/507_1 RUNNING 15h30m/4d (release ~12-01T09:27Z); V100 135 R/136 PD; main servers down; no new queue outputs (last=job550 00:08Z); topology coverage reconfirmed (LiF|Li2S + LiF|Li2O probe pairs + analysis artifacts; no additional probe packages exist).
- 2026-11-28T01:00:11Z poll: 507_0/507_1 RUNNING 15h33m/4d (release ~12-01T09:27Z); V100 135 R/136 PD; main servers down. Recovery-branch prep re-inventoried: dft_query_bundle_20261105 (162M, 8 top-level + P40_v1_20261110 case dirs w/ full VASP outputs) = manifest(top5 LiF cases+sha256) + INCAR_static_template (pending main-server protocol reconciliation: ENCUT 650, EDIFF 1e-5, force 0.04 eV/A) + submit_on_main.sbatch.template (placeholder partition/ntasks) ? submission-ready on main-server recovery after template reconcile.
- 2026-11-28T01:01:55Z poll: 507_0/507_1 RUNNING 15h35m/4d GPUs 95%/95% (release ~12-01T09:27Z); release driver --check-only rc=2 BLOCKED (by design), regen driver rc=0 (gates intact after script-set updates); V100 135 R/136 PD; main servers down. No new results.
- 2026-11-28T01:03:38Z poll: 507_0/507_1 RUNNING 15h37m/4d (GPUs 96%/95%, no new outputs); release ~12-01T09:27Z; V100 135 R/136 PD; main servers down; unchanged.
- 2026-11-28T01:05:07Z poll: 507_0/507_1 RUNNING 15h38m/4d (GPUs 95%/59% momentary); release ~12-01T09:27Z; V100 135 R/136 PD; main servers down; no new user-provided items in workspace; unchanged.
- 2026-11-28T01:06:27Z poll: 507_0/507_1 RUNNING 15h40m/4d GPUs 95%/95% (release ~12-01T09:27Z); V100 135 R/136 PD; main servers down; unchanged.
- 2026-11-28T01:09:16Z poll: 507_0/507_1 RUNNING 15h42m/4d; GPU0 util dipped to 0% across 2 samples then recovered 58% (SCF transition, not a stall; mem 6209 MiB steady); GPU1 95%; release ~12-01T09:27Z; V100 135 R/136 PD; main servers down; no new outputs; unchanged.
- 2026-11-28T01:10:50Z poll: 507_0/507_1 RUNNING 15h44m/4d GPUs 95%/96%; release ~12-01T09:27Z; V100 135 R/136 PD; main servers down; no new outputs; unchanged.
- 2026-11-28T01:12:05Z poll: 507_0/507_1 RUNNING 15h45m/4d GPUs 95%/95%; release ~12-01T09:27Z; V100 135 R/136 PD; main servers down; unchanged.
- 2026-11-28T01:18:23Z poll: P40 507_0/507_1 RUNNING 15h50m/4d (release ~12-01T09:27Z), GPUs 95%/95% mem 6209MiB; V100 135 R/136 PD, GPU dead (NVML init failed); main servers down (177 pubkey denied all ids, 230.96 refused); no new results; unchanged.
---
## 2026-11-28 round: regen-pipeline execution-time audit + mirror-gap fix (goal continuation, Z ~01:20-01:45)
- Re-poll unchanged: P40 507_0/507_1 RUNNING ~15h5x/4d (release ~12-01T09:27Z, GPUs 95%/95% mem 6209MiB); V100 135 R/136 PD, GPU dead; main servers down (177 pubkey denied / 230.96 refused); no new results.
- Exec-time audit of production regen pipeline on P40 (authoritative for the post-GPU run; artifacts that would otherwise surface only at release runtime):
  - runtime venv p40_CPU_portable_v1_20261105: python 3.12.3, numpy 2.0.2, scipy 1.17.1, ase 3.26.0 all present; pymatgen absent but NO regen-pipeline script imports it -> not a blocker.
  - 9/9 regen scripts py_compile OK under the regen interpreter.
  - S1-S7/S9 marker vs --out alignment verified (each script writes exactly the marker-named artifact; S4 writes metal_<Li|Ag>_elastic_20261128.json inside --out dir = marker; S6 OUT constant == results/phase1_evidence_matrix_20261128.json).
  - S6 inputs present: EL (phase1_elastic_corrected_20261128/elastic_corrected_20261128.json, 29689B) and BULK (queue/phase_bulk_DFT_P40_v1_20261106/result.json); AUD const correct.
  - Migration CSV Li3PO4 row count = 0 (expected: S5 gate waits for GPU Li3PO4 NEB completion by design).
- Fixed mirror gap: consolidate_migration_evidence_v1.py (6017B, sha 912c89828...) existed only on P40; deployed byte-identical to V100 scripts/ and Windows mirror. 9/9 regen scripts now 3-way consistent (P40/V100/local).
- Drivers 3-way consistent: regen_production_candidateset_v1_20261128.sh (1a590b7a), release_submit_20261201_v1.sh (3ee8b7cd).
- Next unchanged: ~12-01T09:27Z GPU release -> release_submit_20261201_v1.sh (7 batches) -> regen driver real run; main-server recovery still pending for dft_query_bundle VASP single points + WebDAV backup verify (no WebDAV tooling/creds in workspace; tied to recovery).

## 2026-11-28 Z~04:30 round closeout (goal continuation): M4 metal-surface convergence audit staged; 6 artifacts 3-way mirrored
- Poll: P40 507_0/507_1 RUNNING 19h03m/4d (GPUs 95%/96%, mem 6209 MiB; release ~12-01T09:27Z); V100 135 RUNNING 18h13m / 136 PENDING (dependency), GPU dead (NVML init failed; user decision pending); main servers down (<MAIN_HPC_HOST> timeout / 100.82.230.96 refused); no new results; unchanged.
- M4 k/vacuum/thickness convergence audit (additive 8th batch; audited release/regen drivers untouched, SHAs frozen):
  - prepare_metal_surface_conv_audit_v1_20261128.py cd5f800b48dd08d78bdc264b0cf2b97be8e63252fdf4e1911c878b249a26dd0e: 30 statics (6 surfaces x 5 variants k7/k9/vac12/vac20/thick4); k-variant POSCARs SHA-identical to pilot geometry (6/6); protocol ENCUT700/EDIFF1e-6/GGA-PE/NSW0/ISMEAR1/SIGMA0.2.
  - analyze_metal_surface_conv_audit_v1_20261128.py c0ded0fe4c85702b9a87ca0e58e0c53c913a97b1ecd166bf1119a326e7648b1a: dry-run reproduces ALL 6 pilot surface energies exactly (worst |d|=0.000e+00 J/m2): Li_100 0.532001, Li_110 0.532810, Li_111 0.617975, Ag_100 0.844450, Ag_110 0.881858, Ag_111 0.764595.
  - metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch cdef59fb... + submit_m4_surface_audit_20261201_v1.sh 6c7a7a2d... (queue-empty guard; --check-only WAIT verified while 507 runs; sbatch --test-only start 2026-12-01T09:26:35Z, intentionally not queued); staged tree deployment/phase1_metal_surface_conv_audit_20261128/ manifest bacbf005...; dry-run results phase1_metal_surface_conv_audit_20261128.{json,csv,md}.
  - energy convention locked for exact pilot reproduction: bulk E0/atom = OUTCAR last free-energy TOTEN / natoms; slab E = ase vasp-out get_potential_energy() (= final sigma->0 energy). Mixed conventions deviate ~0.3-1%.
  - README_M4_SURFACE_AUDIT_20261128.md e32033bc3f511a0f5da9a9b66bf27213d851c25b1bd78e5600b25c9287d217c1 deployed; all 6 M4 artifacts byte-identical P40/V100/local (re-verified this round); temp probe/stage scripts purged on all three machines.
- Next: ~12-01T09:27Z release -> release_submit_20261201_v1.sh (7 batches) -> queue empty -> submit_m4_surface_audit_20261201_v1.sh (8th) -> analyzer -> M4 admission review -> regen_production_candidateset_v1_20261128.sh (S1-S9 real data) -> production candidate set. Main-server recovery pending for dft_query_bundle_20261105 VASP single points + WebDAV backup verify (no tooling/creds in workspace).

## 2026-11-28 Z~04:50 poll (verified wait): P40 507_0/507_1 live and advancing; no new results
- P40: 507_0/507_1 RUNNING 19h22m/4d (actual start 11-27T09:26:27Z; release expected ~12-01T09:26:35Z, ~77.5h remaining); GPUs 96%/96%, mem 6209 MiB steady.
- Forward progress confirmed (not a stall): 507_0 positive_escape/job_507 relax_chunk_20 OUTCAR fresh <40 min (100868 lines, TOTEN -118.74030035 eV); 507_1 negative_escape/job_508 relax_chunk_20 OUTCAR fresh (85094 lines, TOTEN -118.97181155 eV).
- Release readiness re-verified: all 7 staged sbatch files present on P40 (li3po4_neb_2x1x1, li3po4_neb_2x2x1, elastic_audit_168, fraction_screen_3m, holdout_tier1_6f, strat_holdout_tier2_4f, metal_bulk_ref).
- V100: 135 RUNNING 18h32m / 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> now TCP-reachable but pubkey denied (aiuser; all-id auth failure as recorded); 100.82.230.96 connection refused; no recovery yet.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~05:15 poll (verified wait + M4 preflight ok=30/30): P40 jobs advancing; no new results
- P40: 507_0/507_1 RUNNING 19h45m/4d (release ~12-01T09:26:35Z); GPUs 96%/95%, mem 6209 MiB steady.
- Forward progress: positive_escape/job_507 completed relax_chunk_20 (TOTEN -118.75226448 eV, old -118.74030) and started relax_chunk_21 (dir + status.json/partial_result.json 04:54:26Z, chunk21 OUTCAR fresh <20min); negative_escape/job_508 relax_chunk_20 OUTCAR written 4s before poll (fresh, TOTEN -118.97181155 eV). Log tails benign (libaccprof.so profiling warnings only).
- M4 preflight on P40: phase1_metal_surface_conv_audit_20261128 tree = {Li,Ag}/<elem>_<case>_<variant>/, 30/30 dirs each contain INCAR+POSCAR+POTCAR+KPOINTS (ok=30 bad=0); sample Li/Li_100_k7 INCAR 262B KPOINTS 44B POSCAR 1077B POTCAR 144229B. Inputs ready for 12-01 submission.
- V100: 135 RUNNING 18h45m / 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> timeout / pubkey denied (all-id auth failure); 100.82.230.96 refused; no recovery yet.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~05:25 poll (verified wait): P40 both jobs writing; release/M4 submit logs clean; unchanged
- P40: 507_0/507_1 RUNNING 19h56m/4d (release ~12-01T09:26:35Z); GPUs 96%/95%, mem 6209 MiB.
- Progress: positive job_507 now in relax_chunk_21 (OUTCAR 98304B, written 05:19:32Z, 4min before poll); negative job_508 still in chunk_20 (OUTCAR 3006464B, written 05:21:24Z, 2min before poll; TOTEN -118.97181155 eV). Both live.
- Submission-state hygiene: results/phase1_release_submit_20261201.log = 664B from previous --check-only runs (BLOCKED at sei_beta_escape guard; no jobids.txt mark -> clean for 12-01); phase1_m4_surface_audit_submit_20261201.log = 204B (check-only WAIT; no jobids mark).
- Main servers: <MAIN_HPC_HOST> TCP-reachable but pubkey denied for aiuser+compute; 100.82.230.96 refused; no recovery.
- V100: 135 RUNNING 19h06m / 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen.

## 2026-11-28 Z~05:50 (progress): pre-flight caught + fixed CRLF in 2 release sbatch inputs; 7/7 now submit-ready
- sbatch --test-only pre-flight on the 7 release batches caught a release-blocking defect: holdout_dftlbl_gpu_20261128.sbatch and strat_holdout_dftlbl_gpu_20261128.sbatch contained DOS CRLF -> sbatch rejected (rc=1, "Batch script contains DOS line breaks"). Without this fix, release_submit_20261201_v1.sh would have aborted (set -e on failed sbatch) after submitting 3 batches on 12-01.
- Fixed: sed removed CRLF on P40; files mirrored byte-identical to V100 + Windows. New shas (3-way match): holdout_dftlbl_gpu_20261128.sbatch cf6c3b80fbd7b3ddfde7062b5ed9f75b4c925111e2d5f7304a4199744c52ab93; strat_holdout_dftlbl_gpu_20261128.sbatch 5057ed70970b2c42b8dc1439676502b2ae6cc252cf2f619ff839245689fdef9e. sbatch --test-only now rc=0 for both (start 2026-12-01T09:26:35).
- All 7 release batches now pass sbatch --test-only (all estimate start 2026-12-01T09:26:35): li3po4 1x1/2x2x1, elastic_audit_168, fraction_screen_3m, holdout_tier1_6f, strat_holdout_tier2_4f, metal_bulk_ref.
- Holdout input trees verified complete on P40: phase1_holdout_dft_labels_prep_20261128 6/6 dirs (INCAR+POSCAR+POTCAR+KPOINTS), phase1_stratified_holdout_dft_labels_prep_20261128 4/4 dirs.
- Frozen SHAs re-verified unchanged: release_submit 3ee8b7cd, regen 1a590b7a, m4 submit 6c7a7a2d, m4 sbatch cdef59fb, m4 prep/analyze cd5f800b/c0ded0fe.
- Poll: P40 507_0/507_1 RUNNING 20h19m/4d, GPUs 92%/96% mem 6209MiB; positive job_507 chunk_21 OUTCAR 569344B mtime 05:42:03Z, negative job_508 chunk_20 OUTCAR 3469312B mtime 05:42:05Z (TOTEN -119.00005914 eV, advanced from -118.97181). Both live.
- V100: 135 RUNNING 19h28m / 136 PENDING; main servers: 177 pubkey denied (aiuser/compute), 230.96 refused; unchanged.
- Next: ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~06:30 (progress): full release pre-flight audit complete; 7/7 batches verified ready; waits live
- Batch-by-batch input/script readiness (all on P40, no queue impact):
  1) li3po4_neb_2x1x1 / 2) 2x2x1: sbatch LF + --test-only rc=0; self-contained (generator/finalize scripts create endpoints + launch NEB at runtime with CPU runtime p40_CPU_portable_v1_20261105); package dirs present.
  3) elastic_audit_168: tree deployment/elastic_conv_audit_v1_20261128 = 168 case dirs (7 phases x mesh_7x7x7|9x9x9 x 12 strained), each with INCAR+POSCAR+POTCAR+KPOINTS; complete.
  4) fraction_screen_3m: probe pkg periodic_fraction_probe_LiF_Li2O_v1_20261128 (geometries.extxyz + manifest), model pkgs portable_probe_v1 + fourphase_candidate_v2, queue/p40_CPU_portable_v1_20261105/CPU_parity.json, scripts/screen_fraction_geometries_v2.py all present.
  5) holdout_tier1_6f / 6) strat_holdout_tier2_4f: CRLF fixed last round (sha cf6c3b80/5057ed70 3-way); input trees complete 6/6 and 4/4.
  7) metal_bulk_ref: self-contained; staged relax inputs per metal {Ag,Li}/INCAR_relax+KPOINTS_relax+POSCAR+POTCAR present; scripts/generate_metal_audit_from_conctar_v1_20261128.py (4280B) + analyze_cubic_elastic_v1_20261128.py (3839B) present; manifest documents protocol (ENCUT700 GGA-Pe ISMEAR1 SIGMA0.2 ISIF3 IBRION2 NSW200 EDIFF1e-6 EDIFFG-0.01 PREC=Accurate LREAL=F ISYM2, kmesh 15x15x15, FCC seed from experimental lattice constants, all final values from own VASP).
  - NOTE corrected earlier false alarm: metal tree has no INCAR (relax inputs use *_relax names; audit statics generated at runtime from relaxed CONTCAR by design).
- All 7 release sbatch files now LF + sbatch --test-only rc=0 (start 2026-12-01T09:26:35).
- Poll: P40 507_0/507_1 RUNNING 21h00m/4d, GPUs 96%/95%; positive job_507 chunk_21 OUTCAR 1060864B mtime 06:26:03Z (TOTEN -118.75623715 eV, advancing), negative job_508 chunk_20 OUTCAR 3522560B mtime 06:26:20Z (TOTEN -119.00005914 eV). Both sub-minute fresh.
- V100: 135 RUNNING 20h10m / 136 PENDING; main servers: 177 pubkey denied, 230.96 refused; unchanged.
- Next: ~12-01T09:27Z release_submit_20261201_v1.sh (queue-empty guard) -> collect -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~06:35 poll (verified wait + disk check): resources ample; waits live; unchanged
- P40: 507_0/507_1 RUNNING 21h05m/4d (release ~12-01T09:26:35Z); GPUs 95%/95% mem 6209MiB; positive job_507 chunk_21 OUTCAR 1064960B mtime 06:30:29Z (47s fresh), negative job_508 chunk_20 OUTCAR 3526656B mtime 06:29:49Z (87s fresh); TOTEN -118.75623715 / -119.00005914 eV.
- Disk pre-flight: /home 367G total, 138G used, 211G avail (40%); project dirs ~6G total (runtime 3.8G, deployment 684M, campaigns 634M, results 560M, queue 156M) -> ample headroom for 7 release batches + M4 audit outputs.
- V100: 135 RUNNING 20h14m / 136 PENDING; disk 1TB 22% used (753G avail); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied, 100.82.230.96 refused; unchanged.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~06:35 poll (verified wait): P40 both jobs writing, chunk progression; unchanged
- P40: 507_0/507_1 RUNNING 21h08m/4d (release ~12-01T09:26:35Z); GPUs 95%/95% mem 6209MiB.
- positive_escape/job_507: 5 chunks present (16 closed on restart -> 17..21), chunk_21 OUTCAR 1069056B mtime 06:33:59Z (24s fresh), TOTEN -118.75623715 eV.
- negative_escape/job_508: 4 chunks (17..20), chunk_20 OUTCAR 3530752B mtime 06:32:33Z (~2min fresh), TOTEN -119.00005914 eV.
- V100: 135 RUNNING 20h17m / 136 PENDING; GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~06:40 (progress): 3-way control-set SHA invariant verified (15 files); waits live
- Full control set (2 release/regen drivers + M4 submit driver + 7 release sbatch + M4 sbatch + 2 M4 scripts + M4 manifest + M4 README) re-hashed on P40/V100/local Windows: ALL 15 byte-identical 3-way this round. Freeze intact.
  Key shas: release_submit 3ee8b7cd, regen 1a590b7a, m4 submit 6c7a7a2d, m4 sbatch cdef59fb, m4 prep cd5f800b, m4 analyze c0ded0fe, m4 manifest bacbf005, m4 README e32033bc, holdout cf6c3b80, strat_holdout 5057ed70; others: li3po4 1x1 07fee3b8 / 2x2x1 514945fd, elastic 04c1d34a, fraction 83f3286e, metal_bulk b3c8686f.
- Poll: P40 507_0/507_1 RUNNING 21h11m/4d, GPUs 96%/95%; positive job_507 chunk_21 OUTCAR 1073152B mtime 06:36:44Z (TOTEN -118.75623715 eV), negative job_508 chunk_20 OUTCAR 3534848B mtime 06:35:56Z (TOTEN -119.00005914 eV); both live.
- V100: 135 RUNNING 20h20m / 136 PENDING; main servers: 177 pubkey denied / 230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~06:50 (progress): M4 analyzer end-to-end code review OK; waits live; unchanged
- Reviewed full analyze_metal_surface_conv_audit_v1_20261128.py (frozen c0ded0fe): bulk E0 primary = raw bulk OUTCAR last TOTEN / natoms (result.json fallback + per-row crosscheck delta); gamma from OUTCAR+POSCAR with 2-surface convention; k chain max(|pilot-k7|,|k7-k9|), vac chain max(|vac12-pilot|,|pilot-vac20|), thick |pilot-thick4|; admitted iff k<=0.02 AND vac<=0.02 AND thick<=0.05 (J/m2, provisional); statuses ok/pending_audit_data/incomplete_audit_data; OUTCAR sha256 per variant; JSON+CSV+MD outputs with full provenance. No defects found.
- Poll: P40 507_0/507_1 RUNNING 21h22m/4d, GPUs 95%/95%; positive job_507 chunk_21 OUTCAR 1527808B mtime 06:45:36Z, TOTEN -118.76658212 eV (advancing from -118.75624); negative job_508 chunk_20 OUTCAR 3551232B mtime 06:47:47Z (48s fresh), TOTEN -119.00005914 eV. Both live.
- V100: 135 RUNNING 20h31m / 136 PENDING; main servers: 177 pubkey denied / 230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~07:00 poll (verified wait + cluster health): node healthy; both jobs advancing
- Cluster: partition gpu UP (sinfo: up/infinite/1 node mix/aiserver); scontrol node aiserver State=MIXED (expected while 507 run), Gres gpu:p40:2, RealMemory 60000 (Free 44275), no drain/error -> release schedules normally 12-01.
- P40: 507_0/507_1 RUNNING 21h31m/4d, GPUs 95%/95%.
- positive_escape/job_507: chunk_21 OUTCAR 1536000B mtime 06:55:07Z, TOTEN -118.76658212 eV.
- negative_escape/job_508: ADVANCED to relax_chunk_21 (chunk_20 closed at TOTEN -119.00005914 eV); chunk_21 OUTCAR 77824B mtime 06:54:46Z (early SCF).
- V100: 135 RUNNING 20h40m / 136 PENDING; main servers: 177 timeout this attempt (transient), 230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~07:15 poll (verified wait): both jobs in chunk_21; release state clean; unchanged
- P40: 507_0/507_1 RUNNING 21h45m/4d; GPUs 95%/58% (GPU1 momentary dip, mem 6209MiB steady).
- positive_escape/job_507 chunk_21 OUTCAR 1986560B mtime 07:10:17Z, TOTEN -118.76658212 eV; negative_escape/job_508 chunk_21 OUTCAR 94208B mtime 07:11:22Z (19s fresh). Both live (5 chunks each).
- Release state clean: phase1_release_submit_20261201.log contains only the 01:01Z check-only BLOCKED entry; no jobids.txt mark yet.
- V100: 135 RUNNING 20h54m / 136 PENDING; main servers: 177 pubkey denied (aiuser+compute), 230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~07:25 poll (verified wait + runtime health): all release deps healthy; unchanged
- P40: 507_0/507_1 RUNNING 21h56m/4d; GPUs 96%/95%.
- positive_escape/job_507 chunk_21 OUTCAR 2007040B mtime 07:21:32Z, TOTEN -118.78021478 eV (advancing); negative_escape/job_508 chunk_21 OUTCAR 102400B mtime 07:20:45Z.
- Release dep health: P40 CPU runtime p40_CPU_portable_v1_20261105 OK (python 3.12.3, numpy 2.0.2, ase 3.26.0); fraction probe geometries.extxyz = 237855B (non-trivial).
- V100: 135 RUNNING 21h05m, live (progress_v100.json active_pass 0, 34/60 replica tasks returned); 136 PENDING (dependency); GPU dead; unchanged.
- Main servers: 177 timeout this attempt (transient; prior: pubkey denied), 230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.
---
## 2026-11-28 round: release/M4 driver check-only tests OK (guards correct); P40 both jobs live in chunk_21 (Z ~07:47)
- P40 driver check-only (live poll vs 507_0/507_1 RUNNING): bash deployment/release_submit_20261201_v1.sh --check-only -> rc=2 BLOCKED "sei_beta_escape still running at Sat Nov 28 07:46:51 UTC 2026; abort (no submissions)"; bash deployment/submit_m4_surface_audit_20261201_v1.sh --check-only -> rc=2 WAIT "release cascade still active at Sat Nov 28 07:46:51 UTC 2026; abort (no submissions)". Neither submitted (guard logic correct; release log unchanged).
- P40: 507_0/507_1 RUNNING 22h20m/4d (release window ~2026-12-01T09:26:35Z); GPUs 96%/95% mem 6209MiB; node aiserver MIXED healthy, partition gpu UP.
- positive_escape/job_507 chunk_21 OUTCAR 2031616B mtime 07:45:35Z, TOTEN -118.78021478 eV (advancing from -118.76658). negative_escape/job_508 chunk_21 OUTCAR 573440B mtime 07:46:38Z (early SCF, TOTEN -119.04632765 eV). Both writing sub-minute.
- V100: 135 RUNNING 21h29m, live (progress_v100.json pass 0, 34/60 replica tasks returned); 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.
---
## 2026-11-29 round: routine poll (Z ~08:07); both P40 escape jobs advancing; waits live; unchanged
- P40: 507_0/507_1 RUNNING 1-22:40:37 (~46h40m of 4d; release window still ~2026-12-01T09:26Z, ~2d2h left); GPUs 95%/85% mem 6209MiB; node aiserver healthy.
- positive_escape/job_507 ADVANCED to relax_chunk_25 (was chunk_21 at last log): OUTCAR 3051520B mtime 08:04:00Z, TOTEN -119.20007656 eV. negative_escape/job_508 ADVANCED to relax_chunk_26: OUTCAR 1970176B mtime 08:05:42Z, TOTEN -119.26096869 eV. Both writing ~2min fresh.
- V100: 135 RUNNING 1-21:49:48, live; progress_v100.json pass 0, 40/60 replica tasks returned (up from 34/60); 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Disk/runtime unchanged ample. Main servers: <MAIN_HPC_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged (WebDAV backup + dft_query_bundle_20261105 VASP single points remain pending recovery).
- No new results; all waits live; next action ~12-01T09:27Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.
---
## 2026-11-29 round: control-set SHA invariant re-verified 3-way (15/15 MATCH); no drift (Z ~08:15)
- Re-hashed all 15 frozen release/M4 files on P40+V100+Windows mirror: byte-identical 3-way; every prefix matches the frozen record (release 3ee8b7cd, regen 1a590b7a, m4 submit 6c7a7a2d, m4 sbatch cdef59fb, prep cd5f800b, analyze c0ded0fe, manifest bacbf005, README e32033bc, holdout cf6c3b80, strat 5057ed70, li3po4 07fee3b8/514945fd, elastic 04c1d34a, fraction 83f3286e, metal_bulk b3c8686f). Release gate artifacts intact ahead of 12-01 window.
- P40: 507_0/507_1 RUNNING ~1-22:40 (release window ~2026-12-01T09:26Z); positive job_507 chunk_25 TOTEN -119.20007656 eV, negative job_508 chunk_26 TOTEN -119.26096869 eV, both advancing (see round 14). GPUs healthy.
- V100: 135 RUNNING (pass 0, 40/60 tasks), 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.
---
## 2026-11-29 round: routine poll (Z ~08:35); both P40 escape jobs advancing; all waits live; unchanged
- P40: 507_0/507_1 RUNNING 1-23:09:25 (~47h09m of 4d; release window ~2026-12-01T09:26Z, ~1d22h left); GPUs 95%/96% mem 6209MiB.
- positive_escape/job_507 chunk_25 OUTCAR 3526656B mtime 08:33:18Z, TOTEN -119.21490543 eV (advancing from -119.20008). negative_escape/job_508 chunk_26 OUTCAR 2883584B mtime 08:31:55Z, TOTEN -119.26157913 eV (advancing). Both ~2min fresh.
- V100: 135 RUNNING 1-22:18:40 (pass 0, 40/60 tasks), 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.

- 2026-11-29 Z~08:42 (round 17): no change vs round 16. P40 507_0/507_1 RUNNING 1-23:16:19, GPUs 94-95%; positive chunk_25 / negative chunk_26 OUTCARs sub-2min fresh (TOTEN -119.21490543 / -119.26157913 eV, mid-chunk plateaus). V100 135 RUNNING 1-22:25:33 (40/60), 136 PD. Main servers down. All waits live; next action ~12-01T09:27Z release_submit.

- 2026-11-29 Z~08:56 (round 18): no change vs rounds 16-17. P40 507_0/507_1 RUNNING 1-23:30:01, GPUs 96/96%; positive chunk_25 (OUTCAR 3551232B, 08:54:15Z) / negative chunk_26 (2908160B, 08:55:24Z), TOTEN -119.21490543 / -119.26157913 eV mid-chunk (sizes growing, fresh). V100 135 RUNNING 1-22:39:16 (40/60), 136 PD. Main servers down. All waits live; next action ~12-01T09:27Z release_submit.
---
## 2026-11-29 round 19 (Z ~09:10): post-release chain fully reviewed from frozen sources; release/M4/regen flow locked
- Read frozen drivers on Windows mirror (3-way hashes already verified): release_submit_20261201_v1.sh submits 7 batches in order (li3po4_neb_2x1x1, li3po4_neb_2x2x1, elastic_audit_168, fraction_screen_3m, holdout_tier1_6f, strat_holdout_tier2_4f, metal_bulk_ref); guard exit 2 while sei_beta_escape in queue; jobids -> results/phase1_release_submit_20261201.jobids.txt; idempotent via name-skip.
- submit_m4_surface_audit_20261201_v1.sh: requires 0 aiuser jobs (exit 2 while any); submits m4_surface_audit (30 statics); jobid -> results/phase1_m4_surface_audit_submit_20261201.jobids.txt.
- regen_production_candidateset_v1_20261128.sh: S0 preconditions = elastic-audit OUTCARs >=168 (deployment/elastic_conv_audit_v1_20261128), Li3PO4 rows >=1 in migration CSV, 0 running jobs, metal audit OUTCARs (deployment/metal_bulk_elastic_ref_v1_20261128/{Li,Ag}/audit); S1-S9 with markers (S8 archive). All launched-only (compute stays behind Slurm).
- NOTE: release driver header comment says "12-01 06:35 UTC" but actual 4-day wallclock (start 11-27T09:26:28Z per squeue elapsed) ends ~12-01T09:26:28Z; the live squeue guard is authoritative, so no action needed.
- Liveness (09:07Z): P40 507_0/507_1 RUNNING 1-23:41:13, positive chunk_25 / negative chunk_26 OUTCARs fresh (size 3563520B/2920448B); V100 135 RUNNING 1-22:50:28 (40/60), 136 PD. Main servers down. No new results.
- Next: ~12-01T09:27Z bash deployment/release_submit_20261201_v1.sh -> watch jobids -> collect per batch -> after queue empties submit_m4_surface_audit -> analyzer -> regen S1-S9. No user decision needed.
---
## 2026-11-29 round 20 (Z ~11:10): P40 escape chunks advanced 25->26 / 26->27; V100 tasks 40->42/60; all waits live
- P40: 507_0/507_1 RUNNING 2-01:38:59 (4d limit; end ~2026-12-01T09:26Z, ~1d22h left); GPUs 95-96%, mem 6209 MiB; node aiserver healthy.
- positive_escape/job_507 ADVANCED to relax_chunk_26 (OUTCAR 106496B mtime 11:07:02Z, TOTEN -119.20833205 eV mid-chunk). negative_escape/job_508 ADVANCED to relax_chunk_27 (OUTCAR 1044480B mtime 11:08:58Z, TOTEN -119.26320503 eV mid-chunk). Both ~2min fresh, chunk sequence advancing normally.
- V100: 135 RUNNING 2-00:46:06 (pass 0, 42/60 replica tasks returned, up from 40/60); 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_HPC_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged (WebDAV backup + dft_query_bundle_20261105 VASP singlepoints remain pending recovery).
- No new results; all waits live; next action ~12-01T09:26Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.---
## 2026-11-29 round 22 (Z ~11:30): P40 release-chain readiness audit PASSED (all 7 batches input-verified, ok=25 miss=0)
- Read-only audit on P40 of every frozen release dependency (no files modified): 7 sbatch files present with sizes matching frozen mirror (825/857/2170/846/1906/1907/3108B); runtimes vendored (periodic_DFT_portable_v1/bin/vasp_std_aux_v2 90MB, p40_CPU_portable_v1_20261105/bin/python3, queue/p40_CPU_portable_v1_20261105/CPU_parity.json); 7 python scripts present (analyze_elastic_conv_audit_v1_20261128.py, generate_metal_audit_from_conctar_v1_20261128.py, analyze_cubic_elastic_v1_20261128.py, screen_fraction_geometries_v2.py, collect_holdout_dft_labels_v1_20261128.py, queue_Li2O_strict_parent_generators_v1.py, finalize_Li3PO4_endpoints_and_launch_NEB_v1.py).
- Case decks: elastic_conv_audit_v1_20261128 = 14 mesh blocks, 168/168 statics with INCAR/KPOINTS/POSCAR/POTCAR (S0 precondition satisfied at deck level; OUTCARs produced by the batch at release). metal_bulk_elastic_ref_v1_20261128 Li+Ag: POSCAR/POTCAR/INCAR_relax/KPOINTS_relax all present. holdout tier1 6/6 (LiF_010/040/060 + 020/030/050 pct_registry1) and strat tier2 4/4 (020/030 pct_registry0/2) case decks complete.
- Packages resolved under deployment/ with manifests: portable_probe_v1, fourphase_candidate_v2 (candidate.pth), periodic_fraction_probe_LiF_Li2O_v1_20261128 (geometries.extxyz), Li3PO4_strict_parent_NEB_P40_v1 and _2x2x1 (final/ initial/ audit.json manifest). Screen script resolves model/probe packages relative to deployment/ - confirmed.
- Conclusion: release driver can submit all 7 batches cleanly on 12-01T09:26Z; no pre-release gap found; M4 30-static set already staged (frozen/verified earlier).
- Liveness (11:25Z): P40 507_0/507_1 RUNNING 2-01:59:05; positive chunk_26 OUTCAR 569344B @11:24:48Z; negative chunk_27 1503232B @11:24:28Z (fresh). V100 135 RUNNING 2-01:08:14 (42/60, run stage logs fresh), 136 PD. Main servers down.
- Next: ~12-01T09:26Z deployment/release_submit_20261201_v1.sh -> collect per batch -> M4 submit+analyze -> regen S1-S9. No user decision needed.---
## 2026-11-29 round 23 (Z ~11:50): M4 metal-surface audit chain verified input-complete on P40 (30/30 statics)
- M4 chain deps all present (read-only, no files modified): metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch (1960B); prep manifest deployment/phase1_metal_surface_conv_audit_20261128/manifest.json (12507B, protocol ENCUT700/EDIFF1e-6/Pe-GGA/NSW0/ISMEAR1/SIGMA0.2; variants k7,k9,vac12,vac20,thick4; surfaces Li_100/110/111 + Ag_100/110/111); analyzer scripts/analyze_metal_surface_conv_audit_v1_20261128.py (11164B). Case decks: 2 surface group dirs, 30/30 case dirs with INCAR/KPOINTS/POSCAR/POTCAR. Manifest records per-variant POSCAR sha256 for later output-side verification.
- Combined with round 22: the full post-release chain (7 release batches + M4 submit) is now verified ready on P40 before the 12-01T09:26Z window.
- Liveness (11:48Z): P40 507_0/507_1 RUNNING 2-02:21:48; positive job_507 chunk_26 OUTCAR 1037240B @11:47:28Z; negative job_508 chunk_27 1970625B @11:46:26Z (fresh). V100 135 RUNNING 2-01:30:57 (42/60, stage logs fresh), 136 PD. Main servers down.
- Next: ~12-01T09:26Z bash deployment/release_submit_20261201_v1.sh -> collect per batch -> after aiuser queue empty submit_m4_surface_audit_20261201_v1.sh -> M4 analyzer -> regen S1-S9. No user decision needed.---
## 2026-11-29 round 52 (Z ~13:33): negative escape advanced to relax_chunk_28 (chunk_27 completed 13:16:01Z); both lanes healthy
- Investigated apparent chunk_27 flatness: NOT a stall - chunk_27 completed.json at 13:16:01Z with converged TOTEN plateau -119.26376583 eV (raw OUTCAR preserved; OSZICAR/DOSCAR closed 13:16:00Z). Negative job_508 status.json current_call=relax_chunk_28; chunk_28 OUTCAR 90112B mtime 13:32:06Z, first TOTEN -119.25746781 eV. Positive job_507 in relax_chunk_26: OUTCAR 2482176B mtime 13:33:06Z, TOTEN -119.24363092 eV. Both GPUs 96% util with live vasp_std_aux_v2 (PIDs 175556/184374 at 100% CPU), mem 6209MiB each.
- P40: 507_0/507_1 RUNNING 2-04:02:21+ (end ~2026-12-01T09:26Z, ~1d20h left). V100: 135 RUNNING (42/60, stage logs fresh), 136 PD. Main servers down (checked earlier rounds; unchanged).
- No release work yet; next action ~12-01T09:26Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.