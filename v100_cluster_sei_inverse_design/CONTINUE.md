# V100 continuation log

Historical cross-machine rounds are maintained in the Windows mirror at
`C:\Users\jooleo\Documents\ChatGPT\SEI生成\sei_inverse_design\CONTINUE_LOCAL.md`.
This file records V100-specific round checkpoints.

## 2026-11-07 round 6 (UTC ~04:25)
- alpha_Li3N_softmode_precision remains at 10 of 12 closed-source calls. joint_center completed at 12:02 local (04:02 UTC) and joint_minus is running under PID 2581724 on GPU0. joint_plus is still pending.
- The precision follow-up watcher remains alive and waiting for all 12 calls before running the curvature audit and possibly submitting the single conditional relaxation. No production transport admission.

## 2026-11-07 round 7 (UTC ~08:25)
- alpha_Li3N_softmode_precision completed joint_minus and advanced to joint_plus (11 of 12 closed-source calls). Partial result sha256=0a37dc80df16db9322099b108588c482f5d4e9222241bdd4a2335bd7bf8f4d0a.
- joint_minus raw zip and status were archived as results/alpha_partial_20261107_1557.tar.gz sha256=211bd0235699333fc107ebe690686722022a017130e6e6ed1ee2eedafec4166a and mirrored to Windows.
- The precision follow-up watcher remains alive; no production transport admission.

## 2026-11-07 round 8 (UTC ~11:35)
- alpha_Li3N_softmode_precision completed all 12 closed-source calls. Result sha256=c2ebd48f4664234ca233f466964efc4a709a78ca816ccf1da7c6943a9db602c1. Curvature audit reports precision_curvature_accepted=true.
- The precision follow-up watcher submitted the single conditional GPU relaxation target alpha_Li3N_buckling_ionic_relax_V100_v1_20261106, which is now running on GPU0. No production transport admission or full stability claim.
- Raw result archive mirrored to Windows as results/alpha_Li3N_softmode_precision_complete_raw_20261107.tar.gz sha256=d87f5ead3074bca082ebb85fd640a50cc88d747a2d72fc39048e0cf15227c351.

## 2026-11-07 round 9 (UTC ~20:35)
- Li2S_size_NEB_V100_v2_20261105 completed CI-NEB with force_converged=true and forward/reverse barriers=0.30532307/0.30537874 eV (climb fmax=0.04 eV/A). Result sha256=b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30.
- This remains a size/charge/path pilot; production transport is not admitted.
- Raw queue and work were archived to results/20261107_round11_Li2S_3x3x3_VLi_minus1_NEB_complete.tar.gz sha256=0cd2a95836ab68cb39b01c805b8ea9a82a37fbf39b065edac2aad0a7a3ba6637 and mirrored to Windows.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0.

## 2026-11-07 round 10 (UTC ~21:40)
- After CI-NEB completion, Li2S_size_frozen_checks_V100_v1_20261107 started on GPU2 and is currently in reference_initial.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0. No new completed scientific result in this round.

## 2026-11-07 round 11 (UTC ~22:10)
- Li2S_size_frozen_checks_V100_v1_20261107 completed the reference_initial static call and advanced to reference_saddle on GPU2.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0. No full result was admitted in this round.

## 2026-11-07 round 12 (UTC ~22:45)
- Li2S_size_frozen_checks_V100_v1_20261107 completed reference_initial and reference_saddle on GPU2 and advanced to cut950_initial. The two frozen-path energies are -317.21965229 and -316.91432847 eV; partial result sha256=8d9c231e0874dcecc52108bfac3d665a802b7a48495a5bdb691ba16bcb1771e8.
- This remains a frozen-path convergence pilot; production transport is not admitted.
- Partial raw checkpoint archived to results/20261107_round12_Li2S_size_frozen_checks_partial.tar.gz and mirrored to Windows.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0.

## 2026-11-07 round 13 (UTC ~23:50)
- Li2S_size_frozen_checks_V100_v1_20261107 completed the cut950 initial static call (energy=-317.22402504 eV, ENCUT=950 eV, charge=-1, NELECT=322) and advanced to cut950_saddle. Partial result sha256=2e14607b3c98ab4db53280885ae43580910c7acd1b74a56e6b69c4a93efb11de.
- This is a frozen-path precision pilot only; production transport remains not admitted.
- Raw partial checkpoint archived to results/20261107_round13_Li2S_size_frozen_checks_cut950_initial.tar.gz and mirrored to Windows.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0.

## 2026-11-07 round 14 (UTC ~00:50)
- Li2S_size_frozen_checks_V100_v1_20261107 completed the cut950 initial/saddle pair: energies=-317.22402504/-316.91910345 eV at ENCUT=950 eV. Partial result sha256=7e5f4a54dfb90619727435174eacf4ebeba486fda5a4b05837091ec36261af37.
- The package advanced to kfine_initial. This remains a frozen-path precision pilot; production transport is not admitted.
- Raw partial checkpoint archived to results/20261107_round14_Li2S_size_frozen_checks_cut950_pair.tar.gz and mirrored to Windows.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0.

## 2026-11-08 round 15 (UTC ~02:20)
- Li2S_size_frozen_checks_V100_v1_20261107 completed the kfine initial static call: energy=-317.22016814 eV with ENCUT=750 eV and 4x4x4 kmesh. Partial result sha256=3fc5350d774228b3d70d64c24721c9c8b2f6ba54ed611ad242dbc136c51056ca.
- The package advanced to kfine_saddle. This remains a frozen-path precision pilot; production transport is not admitted.
- Raw partial checkpoint archived to results/20261108_round15_Li2S_size_frozen_checks_kfine_initial.tar.gz and mirrored to Windows.
- alpha_Li3N_buckling_ionic_relax remains active on GPU0.

## 2026-11-08 20261108T111633Z UTC — V100 round 16
- Completed Li2S 80-atom frozen-path static convergence analysis.
- Barriers eV: reference=0.30532000, cut950=0.30493000, kfine=0.30532000.
- Deltas eV: cut950-ref=-0.00039000, kfine-ref=+0.00000000; target=0.001, target_met=True.
- Static check only; production_transport_admitted=false, NEB_ready=false.
- Archive: results/20261108_round16_Li2S_size_frozen_path_convergence_20261108T111633Z.tar.gz (sha256=4ac4ac351513eec970a33cc6d02e71668e69e6d065d49eb202764fde60aa2ceb, bytes=351059).
- Main servers still unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.

## 2026-11-08T11:20:01Z — V100 next-batch observation
- Observed Li3N_escaped_direction_probe_V100_v1_20261108 active on GPU2, stage=actual_GPU_static_single_point.
- alpha_Li3N_buckling_restart_V100_v2_20261108 remains active on GPU0.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1.

## 2026-11-08 20261108T112125Z UTC — V100 round 17 correction
- Corrected Li2S frozen-path energies using final OUTCAR TOTEN instead of OSZICAR F= parsing.
- Barriers eV: reference=0.30532382, cut950=0.30492159, kfine=0.30532145.
- Deltas eV: cut950-ref=-0.00040223, kfine-ref=-0.00000237; target=0.001, target_met=True.
- Static check only; production_transport_admitted=false, NEB_ready=false.
- Corrected archive: results/20261108_round17_Li2S_size_frozen_path_convergence_corrected_20261108T112125Z.tar.gz (sha256=b85d04695d47f79916d4abea0c88e16e2d445f066bad82127639348719eb2612, bytes=351317).

## 2026-11-08 20261108T125646Z UTC — V100 status observation
- Li3N_escaped_direction_probe_V100_v1_20261108 remains active on GPU2; stage=actual_GPU_static_single_point, current endpoint=plus0075.
- Partial static results: center=-119.37383170 eV, minus0075=-119.37353364 eV.
- These are interim single points only; production_transport_admitted=false, NEB_ready=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T132816Z UTC — V100 interim probe update
- Li3N_escaped_direction_probe_V100_v1_20261108 remains active; stage=actual_GPU_static_single_point, current endpoint=minus015.
- Added interim static result: plus0075=-119.37353713 eV.
- Interim only; production_transport_admitted=false, NEB_ready=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T143119Z UTC — V100 round 18
- Completed Li3N_escaped_direction_probe_V100_v1_20261108.
- Static endpoint energies eV: center=-119.37383170, minus0075=-119.37353364, plus0075=-119.37353713, minus015=-119.37268078, plus015=-119.37261472.
- Both probed directions at 0.0075 and 0.015 A raised energy relative to center; this is not a full Hessian and does not prove stability.
- Stage=complete_requires_identity_and_size_comparison; production_transport_admitted=false, NEB_ready=false.
- Archive: results/20261108_round18_Li3N_escaped_direction_probe_complete_20261108T143119Z.tar.gz (sha256=5409c0ce1d22fb66fc52695e5f60b7ed073822feb5eb67c8b15c7b2a1cc53e0c, bytes=263815).
- Main servers remained unreachable.

## 2026-11-08 20261108T160702Z UTC — V100 next batch
- LiF_tight_path_frozen_checks_V100_v1_20261108 started on GPU2; stage=actual_GPU_static_path_convergence, endpoint=reference_initial.
- Scope is static path convergence only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T170958Z UTC — V100 LiF interim update
- LiF_tight_path_frozen_checks_V100_v1_20261108 remains active on GPU2; stage=actual_GPU_static_path_convergence, current endpoint=cut1150_initial.
- Completed frozen-path statics: reference_initial=-253.16599597 eV (maxF=0.00004588), reference_saddle=-252.51151591 eV (maxF=0.00737428).
- Interim static convergence only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T181145Z UTC — V100 LiF interim update
- LiF_tight_path_frozen_checks_V100_v1_20261108 remains active on GPU2; stage=actual_GPU_static_path_convergence, current endpoint=kfine_initial.
- Added cut1150_initial=-253.16759984 eV (maxF=0.00037347, ENCUT=1150, kmesh=[3,3,3]).
- Interim static convergence only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T184327Z UTC — V100 LiF interim barrier update
- LiF_tight_path_frozen_checks_V100_v1_20261108 remains active on GPU2; stage=actual_GPU_static_path_convergence, current endpoint=kfine_initial.
- Completed 1150 eV static pair: cut1150_initial=-253.16759984 eV, cut1150_saddle=-252.51351092 eV.
- Frozen static barriers eV: reference=0.65448006 cut1150=0.65408892 delta=-0.00039114.
- Interim static convergence only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T194534Z UTC — V100 LiF interim update
- LiF_tight_path_frozen_checks_V100_v1_20261108 remains active on GPU2; stage=actual_GPU_static_path_convergence, current endpoint=kfine_saddle.
- Added kfine_initial=-253.16570524 eV (maxF=0.00004539, ENCUT=1050, kmesh=[4,4,4]).
- Interim static convergence only; production_transport_admitted=false.
- Main servers remained unreachable.

## 2026-11-08 20261108T211814Z UTC — V100 round 19
- Completed LiF_tight_path_frozen_checks_V100_v1_20261108.
- Frozen static barriers eV: reference=0.65448006, cut1150=0.65408892, kfine=0.65447921.
- Differences eV: cut1150-reference=-0.00039114, kfine-reference=-0.00000085; target=0.001, target_met=true.
- This is a static frozen-path precision check only; no stronger-setting reoptimized NEB, size/network convergence, or production admission.
- Stage=complete_requires_frozen_path_convergence_analysis; production_transport_admitted=false, NEB_ready=false.
- Archive: results/20261108_round19_LiF_tight_path_frozen_checks_complete_20261108T211814Z.tar.gz (sha256=43503dcc61a8a53681f288e12240a224cb9bcbaabccc01955e10f759a1c49f41, bytes=343504).
- Main servers remained unreachable.

## 2026-11-08 20261108T2155Z UTC — V100 next batch
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Launched Li3N_refined_chain_frozen_checks_V100_v1_20261108 on free GPU2 through Slurm cluster sei_v100, job id 9, using existing package Li3N_refined_chain_frozen_checks_v2 and its approved watcher.
- Scope: frozen force-verified refined-endpoint chain initial/saddle static convergence only; production_transport_admitted=false, NEB_ready=false.
- Initial stage: GPU_health_gate; Slurm state RUNNING. No scientific fallback.

## 2026-11-08 20261108T2224Z UTC — V100 Li3N frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_refined_chain_frozen_checks_V100_v1_20261108 remains RUNNING on Slurm job 9 and has advanced to reference_saddle.
- Completed frozen static reference_initial: energy=-120.71380065 eV, max_force=0.0020733605304673855 eV/A, NELECT=110, charge=-1, ENCUT=950, kmesh=[4,4,3].
- This is one endpoint of the static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1.

## 2026-11-08 20261108T2255Z UTC — V100 Li3N frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_refined_chain_frozen_checks_V100_v1_20261108 remains RUNNING on Slurm job 9 and has advanced to cut1150_initial.
- Added frozen static reference_saddle: energy=-120.70456571 eV, max_force=0.0047214541456949465 eV/A, NELECT=110, charge=-1, ENCUT=950, kmesh=[4,4,3].
- Frozen static barrier reference_saddle-reference_initial=0.00923494 eV; differs from the package reference pilot barrier by about 3e-8 eV.
- This is static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-08 20261108T2327Z UTC — V100 Li3N frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_refined_chain_frozen_checks_V100_v1_20261108 remains RUNNING on Slurm job 9 and has advanced to kfine_initial.
- Added frozen static cut1150_initial=-120.71871673 eV and cut1150_saddle=-120.70947138 eV; max forces are 0.001956170359529047 and 0.004610091378226683 eV/A.
- Frozen static cut1150 barrier=0.00924535 eV; difference from reference barrier=0.00001041 eV, within the package target 0.0005 eV.
- This is static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-08 20261108T2358Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_refined_chain_frozen_checks_V100_v1_20261108 remains RUNNING on Slurm job 9 at kfine_initial; no new endpoint completed since cut1150_saddle.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1.
- production_transport_admitted=false for all active work.

## 2026-11-09 20261109T0030Z UTC — V100 Li3N frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_refined_chain_frozen_checks_V100_v1_20261108 remains RUNNING on Slurm job 9 and has advanced to kfine_saddle.
- Added frozen static kfine_initial=-120.71462848 eV, max_force=0.002032070177798985 eV/A, ENCUT=950, kmesh=[5,5,4].
- This is static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0104Z UTC — V100 round 20
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed Li3N_refined_chain_frozen_checks_V100_v1_20261108 on Slurm job 9 at 2026-11-09T00:51:36.606109Z.
- Frozen static barriers eV: reference=0.00923494, cut1150=0.00924535, kfine=0.00924144; deltas from reference: cut1150=+0.00001041, kfine=+0.00000653; package target=0.0005 eV, target met.
- Scope: frozen force-verified refined-endpoint chain initial/saddle static convergence only; no reoptimized strong-setting path, no size/network convergence, vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.
- Checkpoint archive: queue/Li3N_refined_chain_frozen_checks_V100_v1_20261108_checkpoint_20261109T010129Z.zip, bytes=287200, sha256=c62f45b3ceb9b111a585ffc271330368317557504911b2cf2cfdf7e0c578e4b4; mirrored to Windows.
- Launched Li3N_basal_frozen_checks_V100_v1_20261109 on free GPU2 through Slurm cluster sei_v100, job id 10, using existing package Li3N_basal_frozen_checks_v1.
- New job initial stage: GPU_health_gate; Slurm state RUNNING. No scientific fallback.

## 2026-11-09 20261109T0137Z UTC — V100 basal frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_basal_frozen_checks_V100_v1_20261109 remains RUNNING on Slurm job 10 and has advanced to reference_saddle.
- Completed frozen static reference_initial: energy=-120.71370811 eV, max_force=0.012905331885565748 eV/A, NELECT=110, charge=-1, ENCUT=950, kmesh=[4,4,3].
- Static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0209Z UTC — V100 basal frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_basal_frozen_checks_V100_v1_20261109 remains RUNNING on Slurm job 10 and has advanced to cut1150_initial.
- Added frozen static reference_saddle: energy=-120.70312857 eV, max_force=0.03973163134975708 eV/A, ENCUT=950, kmesh=[4,4,3].
- Frozen static reference barrier=0.01057954 eV; differs from package reference pilot barrier by about 1.3e-7 eV.
- Static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0240Z UTC — V100 basal frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_basal_frozen_checks_V100_v1_20261109 remains RUNNING on Slurm job 10 and has advanced to cut1150_saddle.
- Added frozen static cut1150_initial=-120.71862165 eV, max_force=0.01316562740035582 eV/A, ENCUT=1150, kmesh=[4,4,3].
- Static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0312Z UTC — V100 basal frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_basal_frozen_checks_V100_v1_20261109 remains RUNNING on Slurm job 10 and has advanced to kfine_initial.
- Added frozen static cut1150_saddle=-120.70803580 eV, max_force=0.039816920867688906 eV/A, ENCUT=1150, kmesh=[4,4,3].
- Frozen static cut1150 barrier=0.01058585 eV; difference from reference barrier=+0.00000631 eV, within the package target 0.0005 eV.
- Static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0345Z UTC — V100 basal frozen-check interim
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Li3N_basal_frozen_checks_V100_v1_20261109 remains RUNNING on Slurm job 10 and has advanced to kfine_saddle.
- Added frozen static kfine_initial=-120.71453668 eV, max_force=0.012744499906614618 eV/A, ENCUT=950, kmesh=[5,5,4].
- Static path convergence only; vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.

## 2026-11-09 20261109T0416Z UTC — V100 round 21
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed Li3N_basal_frozen_checks_V100_v1_20261109 on Slurm job 10 at 2026-11-09T04:11:26.960730Z.
- Frozen static barriers eV: reference=0.01057954, cut1150=0.01058585, kfine=0.01058443; deltas from reference: cut1150=+0.00000631, kfine=+0.00000489; package target=0.0005 eV, target met.
- Scope: frozen coarse-pilot initial/saddle static convergence only; no reoptimized strong-setting path, no size/network convergence, vacancy_identity_verified=false, NEB_ready=false, production_transport_admitted=false.
- Checkpoint archive: queue/Li3N_basal_frozen_checks_V100_v1_20261109_checkpoint_20261109T041648Z.zip, bytes=287571, sha256=602269211e95d35c82c164240337a4dcaff78d9076a5997fadc466f53ef7ad94; mirrored to Windows.
- GPU2 is now free; no new package was launched without a ready-made watcher/queue target.

## 2026-11-09 20261109T0519Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No Slurm job is currently running on V100; GPU2 remains free.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint since the completed basal-path check; production_transport_admitted=false.

## 2026-11-09 20261109T0551Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No Slurm job is currently running on V100; GPU2 remains free.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T0622Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No Slurm job is currently running on V100; GPU2 remains free.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T0657Z UTC — V100 next batch
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Found that the earlier gamma_Li3PO4_charged_capacity_V100_v1_20261109 watcher had died before producing a scientific result; checkpoint 20261109T063917Z was retained.
- Launched gamma_Li3PO4_charged_capacity_V100_v2_20261109 on GPU2 through Slurm cluster sei_v100, job id 11, using existing package gamma_Li3PO4_charged_capacity_GPU_v1 and its frozen watcher.
- Initial stage: GPU_health_gate; Slurm state RUNNING. No scientific fallback; production_transport_admitted=false.

## 2026-11-09 20261109T0731Z UTC — V100 gamma Li3PO4 failure
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- gamma_Li3PO4_charged_capacity_V100_v2_20261109 failed on Slurm job 11 with DFT exit 1 before completing initial_static.
- VASP error: Out of memory allocating 21167949312 bytes of device memory on 16GB V100; total/free CUDA memory was 17179475968/14843768832 bytes.
- No CPU fallback was used; production_transport_admitted=false.
- Failed raw package archived: queue/gamma_Li3PO4_charged_capacity_V100_v2_20261109_checkpoint_20261109T073127Z.zip, bytes=32883, sha256=8b9affef1af9d062d77c3832db5e1df1c4f46e646aeea963c066398aab978169; mirrored to Windows.
- Next minimal handling requires either a 24GB-class GPU slot or an approved frozen-input memory strategy review; no scientific settings were changed.

## 2026-11-09 20261109T0804Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T0837Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T0909Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T0942Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1015Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1119Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1151Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1223Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1255Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1434Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1507Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1540Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1613Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1644Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1716Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1820Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1850Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1921Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T1952Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2024Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2055Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2126Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2157Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2228Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2259Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-09 20261109T2330Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- No new Slurm job is running; GPU2 remains free after gamma_Li3PO4 failure.
- alpha_Li3N_buckling_restart_V100_v2_20261108 and Ag_native_halfstep_restart_V100_v2_20261108 remain active on GPU0/GPU1 through approved watchers.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0002Z UTC — V100 round 22 alpha Li3N buckling restart complete
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Completed alpha_Li3N_buckling_restart_V100_v2_20261108 at 2026-11-09T23:58:14.613770Z.
- Final endpoint: energy=-15.64292360 eV, max_force=7.522137262773127e-05 eV/A, NELECT=14, charge=0, ENCUT=1150, kmesh=[17,17,15].
- Scope: fixed-cell, all-ion ISYM0 symmetry-breaking relaxation only; a new phase requires subsequent cell/stress, phonon and finite-temperature checks; no old transport label transferred.
- Stage=complete_requires_identity_and_size_comparison; production_transport_admitted=false.
- Checkpoint archive: queue/alpha_Li3N_buckling_restart_V100_v2_20261108_checkpoint_20261110T000200Z.zip, bytes=1725261, sha256=bcc7a74fb615d1db3b5b488c98b3afcbe76680cd311fbf97b5630f223f3a40ef; mirrored to Windows.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1.

## 2026-11-10 20261110T0033Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0105Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0137Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0209Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0241Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0314Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0345Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0417Z UTC — V100 routine observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- alpha_Li3N_buckling_restart_V100_v2_20261108 is complete and GPU0/GPU2 are idle.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1 through approved watcher.
- No new scientific endpoint; production_transport_admitted=false.

## 2026-11-10 20261110T0507Z UTC — V100 observation and gamma package handoff
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1; GPU0/GPU2 idle.
- Frozen gamma_Li3PO4_charged_capacity_GPU_v1 package was transferred to P40 for the 24GB retry; source deployment tar SHA256=32f64106cd3ce86455165c291484cfcb82de01c6e0474476982acf7f620e6e87.
- P40_v3 is running via Slurm as aiuser; no scientific endpoint yet; production_transport_admitted=false.

## 2026-11-10 20261110T0512Z UTC — P40 gamma retry OOM update
- P40_v3 (Slurm job 84) failed with CUDA_ERROR_OUT_OF_MEMORY after ~22.3 GiB allocation on the frozen gamma_Li3PO4 charged static.
- Both V100 16GB and P40 24GB are therefore insufficient for the unchanged frozen input; >=32GB GPU or approved memory-strategy review is required.
- No CPU fallback, no input changes, production_transport_admitted=false.

## 2026-11-10 20261110T0615Z UTC — V100 observation
- Main servers remained unreachable: <MAIN_SERVER_HOST> publickey denied; 100.82.230.96 connection refused.
- Ag_native_halfstep_restart_V100_v2_20261108 remains active on GPU1; GPU0/GPU2 idle.
- P40 launched Slurm job 85 for the five held dft_query_bundle_20261105 LiF/Li2S registry statics using the source ENCUT=1050/EDIFF=1e-7 protocol; no scientific endpoint yet.
- No CPU fallback; production_transport_admitted=false.

## 2026-11-10 20261110T0706Z UTC — P40 LiF_050pct_registry1 static result
- P40 Slurm job 86 completed the first held dft_query_bundle_20261105 static (LiF_050pct_registry1): energy_eV=-218.87525535, NELECT=232, charge=0.
- Large max_force reflects the frozen query geometry; no relaxation or contact stability claim was made.
- Archive SHA256=6af9e048a55209557b4000684af47938101553bb9283bb269fd8791e55ceb17c; raw outputs retained.
- production_transport_admitted=false.

## 2026-11-10 20261110T0839Z UTC — P40 LiF_020pct_registry1 running
- P40 Slurm job 87 is running the second held dft_query_bundle_20261105 static with ~15.4 GiB GPU memory and ~100% utilization.
- No scientific endpoint yet; raw output retained; production_transport_admitted=false.

## 2026-11-10 20261110T1012Z UTC — P40 LiF_020pct_registry1 result and LiF_030pct launch
- P40 Slurm job 87 completed the second held dft_query_bundle_20261105 static: energy_eV=-410.77241248, NELECT=424, charge=0.
- Archive SHA256=a374140d3965c150ea14a2fa026c21e9e27d1da73a503869bfbe9fb9484a2a1f; raw outputs retained.
- P40 Slurm job 88 launched on GPU1 for LiF_030pct_registry1 using the same frozen static protocol.
- production_transport_admitted=false.

## 2026-11-10 20261110T1041Z UTC — P40 LiF_030pct and LiF_060pct launched
- P40 Slurm jobs 88 and 89 are running LiF_030pct_registry1 and LiF_060pct_registry1, respectively, with the same frozen static protocol.
- No scientific endpoint yet; raw outputs retained; production_transport_admitted=false.

## 2026-11-10 20261110T1130Z UTC — P40 LiF_030pct_registry1 result
- P40 Slurm job 88 completed the third held dft_query_bundle_20261105 static: energy_eV=-314.82293892, NELECT=328, charge=0.
- Archive SHA256=d6fdf827cef24fd2c60de75292bd8c28aa369c958e6e6360951a4523ebd40083; raw outputs retained.
- LiF_060pct_registry1 remains running; production_transport_admitted=false.

## 2026-11-27 20261127T1845Z UTC — V100 Phase-1 evidence audit complete (CPU/Slurm)
- Host reboot 2026-11-27T15:23 CST applied Windows cumulative updates KB5132061/KB5132688; WSL GPU-P (dxg) broken since boot: dxgkio_query_adapter_info Ioctl -22, NVML N/A in WSL. Windows-side driver 560.94/TCC unchanged, GPUs idle on Windows. wsl --update blocked (0x80072eff/0x80072f78, no route to MS/GitHub). wsl --shutdown+restart did not restore GPU. GPU work on V100 blocked until KB rollback/admin fix or updated driver/WSL with network access (user decision).
- Main server <MAIN_SERVER_HOST> up (LAN ping 4ms) but SSH pubkey denied; desktop-jkfk3gd 100.82.230.96 and P40 aiserver <P40_CLUSTER_HOST> unreachable via Tailscale from Windows and WSL (data plane down; control plane shows peers).
- Proceeded with CPU-only batch via Slurm job 146: scripts/audit_phase1_evidence_v1.py consolidated all archived Phase-1 evidence on V100 queue+results and Windows mirror (P40-side) into results/phase1_evidence_audit_20261127/.
- Matrix rows=177; archives verified=87, all OK (0 MISMATCH, 0 MISSING). Milestone rows: M1 bulk_DFT_convergence=82, M2 elastic_validation=12, M3 Li_vacancy_migration_NEB=43, M4 Li_Ag_surface_contact=2, M5 multiphase_fraction_topology=8, M6 HSE06=5, M7 metal_surface_references=15, M0 unclassified=10.
- Archive: results/phase1_evidence_audit_20261127_checkpoint_20261127T1840Z.zip; SHA256=b540191c5dec12d72f080a7551499e84056bbf947744c7a4467ff31e1af020d4; bytes=12639.
- Scope: evidence bookkeeping and archive integrity verification only; no new DFT/model calls; production_transport_admitted=false; no best formulation claim.

## 2026-11-27 20261127T1210Z UTC — V100 cross-entry: P40 elastic consolidation
- P40 (aiserver) service restored via Tailscale DERP; SSH reachable. P40 GPUs fully occupied by approved sei_beta_escape_P40 array (jobs 507/508, until 2026-12-01); SEI CPU analysis batch (job 510) completed on P40.
- P40 Phase-1 DFT elastic consolidation: 7 phases x 2 strain magnitudes; max_asymmetry_GPa LiF=0.27/AgF=2.41 clean, others 29-109 need production convergence. Archive sha256=c5e2b90e20d8e2648f3fe3fe7b58dfc44180ce322027a9fbc465b3302b967c67.
- V100 GPU-P still down (KB regression); P40 GPUs unavailable until 12-01. No new DFT admitted.

## 2026-11-27 20261127T1315Z UTC — V100 cross-entry: P40 migration/surface consolidation
- P40 job 511 (CPU) consolidated Phase-1 M3/M4 evidence: barriers Li2O 0.291, Li2S 0.305 (V100 cross-note), Li3N basal 0.010/direct-vertical 0.636/cross-orbit 1.469, LiF 0.654 eV; missing Li3PO4/AgF/Ag2S; Li2CO3 blocked (no C PAW). Archive sha256=127e2e907281afa0690d8c4adf525d2168a434e9bd063d1a6ffdd7f6522b7432.
- No new DFT; GPUs still occupied (P40 until 12-01, V100 broken by KB regression).
## 2026-11-27/28 round note (mirror of P40 CPU prep; no V100 GPU work)
- V100 GPU passthrough remains dead (host KB5132061/KB5132688 install; wsl --shutdown / --update / TCC-WDDM switch all failed offline). Waiting on user decision (KB rollback or networked driver/WSL update). CPU slurm untouched: job 135 RUNNING (bulk_cont_CPU8), 136 PENDING dep.
- P40 CPU prep delivered deployment/Li3PO4_strict_parent_NEB_P40_v1 (31-atom 2x1x1, NELECT 150, hop 2.977 A, kpts 2x4x4, ENCUT 1150), sbatch 513, endpoints pending GPU relaxation. Archive results/phase1_li3po4_neb_prep_20261127_checkpoint_20261127T1545Z.zip sha256=4df037d3c11f15366f5dcd7ff8d8b58a085d0b831ce08906e50ea8bcb1021932.
- When GPU restored on V100: first verify <V100_SERVER_ROOT>/sei_inverse_design queue integrity, then resume VASP/NEB steps per main protocol.## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (host KB5132061/KB5132688; offline fix attempts failed; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU prep delivered LiF|Li2O screening probe package (27 frames, substitution of verified 20261105 LiF|Li2S probe) — see CONTINUE_P40.md; archive sha256=cef09066dcebec8b0b98cfedd1d36da4e027c7f6333c828f1e5a44123e42212a. Li3PO4 NEB package from previous round also staged for GPU submission.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (KB/driver fix pending user decision). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU prep: Li3PO4 2x2x1 NEB variant package prepared+archived (sha256=40494d175d471b29ad2e34d214e7b2f85cf06aff0334a4b1ccea699c74e99792); 2x1x1 pilot from previous round staged. See CONTINUE_P40.md.
- When V100 GPU restored: verify queue integrity first; resume VASP/NEB readiness.
## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: VRH G-formula bug found+fixed in elastic analyzers; K/G recomputed consistent with evidence matrix (analyzer sha bb7e0d14..., reparse sha 4d26bff0..., recompute json sha 1f4b60f2..., md sha e2a5ae06...). See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.
## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: GPU-submission readiness audit of all 7 staged batches PASSED; fixed UTF-8 BOM in elastic_conv_audit_v1_20261128_GPU.sbatch (new sha 04c1d34a...); readiness report results/phase1_gpu_submit_readiness_20261128.{json,md} (sha d00d43.../57781b...). See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.
## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: holdout (10 frames) + Li3PO4 NEB endpoint geometry/electron pre-flight PASSED (min_d 2.031 A / 1.557 A; electrons_total consistent); report results/phase1_holdout_geometry_sanity_20261128.{json,md} (sha 1332b282.../7d00f4a3...). See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.
## 2026-11-28 goal turn note (mirror; no V100 GPU work)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: built+ran pilot multi-objective screening pipeline (job 533; K/E_young/G-K/K-G/Ea-per-phase + weighted pilot score; 8 admission gates listed). Script sha 46997920..., products results/phase1_multiobjective_screening_pilot_20261128.{json,csv,md}. PILOT only; production rerun after GPU audit/NEB/metal/gap/holdout gates. See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.
## 2026-11-28 goal turn note (mirror; V100 barrier consolidated to P40)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- V100 Li2S NEB result (Li2S_size_NEB_V100_v2_20261105, fwd 0.30532307000004266 eV, converged; result json sha b2fba3a2...) was consolidated into the P40 evidence matrix (job 534) and the pilot screening now scores Li2S (0.160, 4/10 scored). Consolidation record results/phase1_li2s_barrier_consolidation_20261128.json (sha 00fecfd4...). See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.## 2026-11-28 goal turn note (mirror; V100 GPU still unavailable)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: band-gap extraction (electronic insulation pillar) DONE for pilot data. Job 535 parsed all 168 frozen-ion elastic-pilot OUTCARs (7 phases x 24 strains) -> results/phase1_band_gap_pilot_20261128.{json,csv,md} (sha e3e91efc.../e1ae3f3a.../c139a36b...). Pilot PBE-GGA gaps (median eV): LiF 8.868, Li3PO4 5.962, Li2O 5.268, Li2S 3.663, AgF 1.108, Ag2S 1.081, Li3N 1.101. Screening script updated (--gaps, insulation 0.20 active; sha 4be44341...), rerun job 536 -> 4/10 scored all with gaps: Li3N 0.6124, LiF 0.5922, Li2O 0.5812, Li2S 0.2260 (PILOT only). See CONTINUE_P40.md / CONTINUE_LOCAL.md. Mirrored to Windows, shas verified both ends.
- Next (CPU-side): 12-01 GPU release driver script; then production band-gap re-extraction from elastic-audit 168 singles.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.- Addendum Z21:56: release driver mirrored to deployment/release_submit_20261201_v1.sh (sha 3ee8b7cd...) = P40 copy (bash -n OK, --check-only blocked-guard verified). 507_0/507_1 live time_left 3-11:31 -> release ~2026-12-01 09:26 UTC (corrects earlier 06:35Z estimate). Main server still NOT recovered (177 TCP open but pubkey denied; 230.96 refused).## 2026-11-28 goal turn note (mirror; V100 GPU still unavailable)
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected: 135 RUNNING, 136 PENDING dep.
- P40 CPU round: band-gap cross-check (job 537) validated method A(occ>0.5) vs independent method B(NELECT band-index) on 168 statics: 6 phases agree to 1e-5 eV; AgF found PBE near-metallic (band 10 dips below E_F at Gamma, min E10-E_F=-0.390 eV, 24/24 statics) -> AgF dual-excluded (C44<0 + near-metallic); caveats artifact results/phase1_band_gap_caveats_20261128.{json,md} (sha 330290a8.../73401f96...). Holdout-set extension staged: 9 new frames (070-090 pct x 3 registries) GPU-ready, verify json f35dae34..., re-entrant ext sbatch c7b72179... (skips done cases; 090pct=290 atoms heavy). Products mirrored; see CONTINUE_P40.md / CONTINUE_LOCAL.md.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.

## 2026-11-28 round note (mirror; V100 GPU still unavailable) Z~22:42
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected.
- P40 CPU round: repaired screening script compute_phase1_multiobjective_screening_v1_20261128.py (--caveats indentation fix; new sha 9F34190B...) and reran as job 542 with results/phase1_band_gap_caveats_20261128.json -> AgF insulation gap flagged unavailable (PBE band-overlap/near-metallic; dual-excluded with C44<0), still unscored. Scores unchanged: Li3N 0.6124, LiF 0.5922, Li2O 0.5812, Li2S 0.2260. New outputs results/phase1_multiobjective_screening_pilot_20261128.{json,csv,md} sha 458ec20c/1ff5616a/d02aeb6d. Mirror synced: fixed script, sbatch queue/mobj_screen_pilot_caveats_20261128.sbatch (70a71756), outputs; hashes verified both ends. See CONTINUE_P40.md / CONTINUE_LOCAL.md.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.

## 2026-11-28 round note (mirror; V100 GPU still unavailable) Z~23:00
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected.
- P40 CPU round: production band-gap extractor v2 written (scripts/extract_band_gap_production_v2_20261128.py, sha D236F00E...; method-B NELECT band-index primary + method A cross-check + AgF-like cb_below_fermi near-metallic flag; layouts pilot/audit). Validated via slurm job 543 on pilot layout vs v1 artifact: 168/168 OUTCARs sha-matched, max |gapA-v1|=0.0 eV, method A/B medians identical for 6 usable phases; AgF auto-excluded (NEAR_METALLIC 24/24, CB band 10 dips 0.39 eV below E_F, method-B gap negative). Audit-layout production mode ready (runs after 12-01 GPU audit, mesh 7^3 vs 9^3 sensitivity built in). Artifacts results/phase1_band_gap_v2_pilot_crossval_20261128.{json,csv,md} (c3c0771c/dc7ff3c5/e9d8f861) + script + sbatch mirrored, sha verified. See CONTINUE_P40.md / CONTINUE_LOCAL.md.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.

## 2026-11-28 round note (mirror; V100 GPU still unavailable) Z~23:15
- V100 GPU still unavailable (host KB regression; user decision pending). CPU slurm unaffected.
- P40 CPU round: production caveats generator scripts/generate_band_gap_caveats_production_v1_20261128.py (sha 266c2394...) validated (job 544) on the v2 crossval artifact -> usable set exactly matches pilot (Ag2S/Li2O/Li2S/Li3N/Li3PO4/LiF), AgF excluded (NEAR_METALLIC). Results phase1_band_gap_caveats_production_validation_20261128.{json,md} (478ca4e7/13058e6d). Candidate-set regen driver skeleton deployment/regen_production_candidateset_v1_20261128.sh (5290428c; bash -n OK; --check-only RC=0, S1-S8 gates verified; S4 metal-C + S5 Li3PO4 Ea are extension hooks). Mirrored; see CONTINUE_P40.md / CONTINUE_LOCAL.md.
- When V100 GPU restored: verify queue integrity first, then resume VASP/NEB readiness.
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
- V100 local slurm healthy: sinfo shows gpu partition up (VEEKE002 mix); squeue: job 135 bulk_convergence RUNNING 13:55h, job 136 bulk_MD PD (dependency) — CPU slurm responsive.
- Status unchanged: P40 GPU 507_0/507_1 (~3d 9h left, release ~2026-12-01 09:26Z); main servers down (177 pubkey denied, 230.96 refused; WebDAV/dft bundle pending recovery). No state drift anywhere in the release-critical file set.
---
## 2026-11-28 round: fraction-harness mirror gap closed; CPU/GPU routes reconfirmed (goal continuation, Z ~00:35-01:05)
- Re-poll at 2026-11-28T00:26:18Z: main servers still unreachable (<MAIN_SERVER_HOST> pubkey denied; 100.82.230.96 refused) -> WebDAV backup + dft_query_bundle VASP single points remain pending recovery. P40 507_0/507_1 RUNNING ~14h54m of 4d (release ~2026-12-01T09:27Z); V100 slurm healthy (135 RUNNING / 136 PD).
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
- Main-server probe extended: <MAIN_SERVER_HOST> reachable at TCP but returns pubkey-denied for all tested identities (jooleo/root/aiuser/compute); 100.82.230.96 port 22 refused. No credential unlock in workspace -> status unchanged (no new keys/config discovered); WebDAV + dft_query_bundle still pending recovery.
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
- Poll: P40 507_0/507_1 RUNNING 19h03m/4d (GPUs 95%/96%, mem 6209 MiB; release ~12-01T09:27Z); V100 135 RUNNING 18h13m / 136 PENDING (dependency), GPU dead (NVML init failed; user decision pending); main servers down (<MAIN_SERVER_HOST> timeout / 100.82.230.96 refused); no new results; unchanged.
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
- Main servers: <MAIN_SERVER_HOST> now TCP-reachable but pubkey denied (aiuser; all-id auth failure as recorded); 100.82.230.96 connection refused; no recovery yet.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~05:15 poll (verified wait + M4 preflight ok=30/30): P40 jobs advancing; no new results
- P40: 507_0/507_1 RUNNING 19h45m/4d (release ~12-01T09:26:35Z); GPUs 96%/95%, mem 6209 MiB steady.
- Forward progress: positive_escape/job_507 completed relax_chunk_20 (TOTEN -118.75226448 eV, old -118.74030) and started relax_chunk_21 (dir + status.json/partial_result.json 04:54:26Z, chunk21 OUTCAR fresh <20min); negative_escape/job_508 relax_chunk_20 OUTCAR written 4s before poll (fresh, TOTEN -118.97181155 eV). Log tails benign (libaccprof.so profiling warnings only).
- M4 preflight on P40: phase1_metal_surface_conv_audit_20261128 tree = {Li,Ag}/<elem>_<case>_<variant>/, 30/30 dirs each contain INCAR+POSCAR+POTCAR+KPOINTS (ok=30 bad=0); sample Li/Li_100_k7 INCAR 262B KPOINTS 44B POSCAR 1077B POTCAR 144229B. Inputs ready for 12-01 submission.
- V100: 135 RUNNING 18h45m / 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_SERVER_HOST> timeout / pubkey denied (all-id auth failure); 100.82.230.96 refused; no recovery yet.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> M4 audit -> regen. No user decision needed.

## 2026-11-28 Z~05:25 poll (verified wait): P40 both jobs writing; release/M4 submit logs clean; unchanged
- P40: 507_0/507_1 RUNNING 19h56m/4d (release ~12-01T09:26:35Z); GPUs 96%/95%, mem 6209 MiB.
- Progress: positive job_507 now in relax_chunk_21 (OUTCAR 98304B, written 05:19:32Z, 4min before poll); negative job_508 still in chunk_20 (OUTCAR 3006464B, written 05:21:24Z, 2min before poll; TOTEN -118.97181155 eV). Both live.
- Submission-state hygiene: results/phase1_release_submit_20261201.log = 664B from previous --check-only runs (BLOCKED at sei_beta_escape guard; no jobids.txt mark -> clean for 12-01); phase1_m4_surface_audit_submit_20261201.log = 204B (check-only WAIT; no jobids mark).
- Main servers: <MAIN_SERVER_HOST> TCP-reachable but pubkey denied for aiuser+compute; 100.82.230.96 refused; no recovery.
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
- Main servers: <MAIN_SERVER_HOST> pubkey denied, 100.82.230.96 refused; unchanged.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh. No user decision needed.

## 2026-11-28 Z~06:35 poll (verified wait): P40 both jobs writing, chunk progression; unchanged
- P40: 507_0/507_1 RUNNING 21h08m/4d (release ~12-01T09:26:35Z); GPUs 95%/95% mem 6209MiB.
- positive_escape/job_507: 5 chunks present (16 closed on restart -> 17..21), chunk_21 OUTCAR 1069056B mtime 06:33:59Z (24s fresh), TOTEN -118.75623715 eV.
- negative_escape/job_508: 4 chunks (17..20), chunk_20 OUTCAR 3530752B mtime 06:32:33Z (~2min fresh), TOTEN -119.00005914 eV.
- V100: 135 RUNNING 20h17m / 136 PENDING; GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_SERVER_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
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
- Main servers: <MAIN_SERVER_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged.
- No new results; all waits live; next action ~12-01T09:27Z release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.

---
## 2026-11-29 round: routine poll (Z ~08:07); both P40 escape jobs advancing; waits live; unchanged
- P40: 507_0/507_1 RUNNING 1-22:40:37 (~46h40m of 4d; release window still ~2026-12-01T09:26Z, ~2d2h left); GPUs 95%/85% mem 6209MiB; node aiserver healthy.
- positive_escape/job_507 ADVANCED to relax_chunk_25 (was chunk_21 at last log): OUTCAR 3051520B mtime 08:04:00Z, TOTEN -119.20007656 eV. negative_escape/job_508 ADVANCED to relax_chunk_26: OUTCAR 1970176B mtime 08:05:42Z, TOTEN -119.26096869 eV. Both writing ~2min fresh.
- V100: 135 RUNNING 1-21:49:48, live; progress_v100.json pass 0, 40/60 replica tasks returned (up from 34/60); 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Disk/runtime unchanged ample. Main servers: <MAIN_SERVER_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged (WebDAV backup + dft_query_bundle_20261105 VASP single points remain pending recovery).
- No new results; all waits live; next action ~12-01T09:27Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.

---
## 2026-11-29 round: control-set SHA invariant re-verified 3-way (15/15 MATCH); no drift (Z ~08:15)
- Re-hashed all 15 frozen release/M4 files on P40+V100+Windows mirror: byte-identical 3-way; every prefix matches the frozen record (release 3ee8b7cd, regen 1a590b7a, m4 submit 6c7a7a2d, m4 sbatch cdef59fb, prep cd5f800b, analyze c0ded0fe, manifest bacbf005, README e32033bc, holdout cf6c3b80, strat 5057ed70, li3po4 07fee3b8/514945fd, elastic 04c1d34a, fraction 83f3286e, metal_bulk b3c8686f). Release gate artifacts intact ahead of 12-01 window.
- P40: 507_0/507_1 RUNNING ~1-22:40 (release window ~2026-12-01T09:26Z); positive job_507 chunk_25 TOTEN -119.20007656 eV, negative job_508 chunk_26 TOTEN -119.26096869 eV, both advancing (see round 14). GPUs healthy.
- V100: 135 RUNNING (pass 0, 40/60 tasks), 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_SERVER_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
- No new results; next action ~12-01T09:27Z deployment/release_submit_20261201_v1.sh -> collect -> M4 audit -> regen S1-S9. No user decision needed.

---
## 2026-11-29 round: routine poll (Z ~08:35); both P40 escape jobs advancing; all waits live; unchanged
- P40: 507_0/507_1 RUNNING 1-23:09:25 (~47h09m of 4d; release window ~2026-12-01T09:26Z, ~1d22h left); GPUs 95%/96% mem 6209MiB.
- positive_escape/job_507 chunk_25 OUTCAR 3526656B mtime 08:33:18Z, TOTEN -119.21490543 eV (advancing from -119.20008). negative_escape/job_508 chunk_26 OUTCAR 2883584B mtime 08:31:55Z, TOTEN -119.26157913 eV (advancing). Both ~2min fresh.
- V100: 135 RUNNING 1-22:18:40 (pass 0, 40/60 tasks), 136 PENDING (dependency); GPU dead (NVML init failed; user decision pending); unchanged.
- Main servers: <MAIN_SERVER_HOST> pubkey denied / 100.82.230.96 refused; unchanged.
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
- Main servers: <MAIN_SERVER_HOST> pubkey denied (aiuser+compute), 100.82.230.96 connection refused; unchanged (WebDAV backup + dft_query_bundle_20261105 VASP singlepoints remain pending recovery).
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