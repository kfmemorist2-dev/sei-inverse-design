# GPU submission readiness audit (2026-11-28, pre-release)

Static input audit of all 7 staged GPU sbatches before 507_0/507_1 release (~2026-12-01 06:35 UTC). No VASP run. Created 2026-11-27T21:10:26Z, updated 2026-11-27T21:11:21Z.

## Runtime
- periodic_DFT_portable_v1 dir/vasp_std_aux_v2/mpirun: True / True / True
- p40_CPU_portable python3 present: True

## Findings
- BUG FIXED: deployment/elastic_conv_audit_v1_20261128_GPU.sbatch had a UTF-8 BOM before #!/bin/bash (sha 274e1f77...). BOM stripped; new sha 04c1d34af869022fc7a571d03c40632fc94b21d8e7068d9a9e2a3729d2f13d5e; content otherwise unchanged. No other sbatch has a BOM.
- Elastic convergence audit (elastic_conv_audit_v1_20261128_GPU.sbatch, gres gpu:2, 8h): 7 phases x 2 meshes (7^3/9^3) x 12 strains = 168 cases; INCAR byte-identical within each block (distinct sha = 1), POSCAR present 168/168. Blocks alternate gpu0/gpu1.
  - Ag2S: mesh7 n=12, mesh9 n=12
  - AgF: mesh7 n=12, mesh9 n=12
  - Li2O: mesh7 n=12, mesh9 n=12
  - Li2S: mesh7 n=12, mesh9 n=12
  - Li3N: mesh7 n=12, mesh9 n=12
  - Li3PO4: mesh7 n=12, mesh9 n=12
  - LiF: mesh7 n=12, mesh9 n=12
- Holdout tier-1 (holdout_dftlbl_gpu_20261128.sbatch): 6/6 case dirs full (POSCAR/INCAR/KPOINTS/POTCAR): LiF_010pct_registry1, LiF_020pct_registry1, LiF_030pct_registry1, LiF_040pct_registry1, LiF_050pct_registry1, LiF_060pct_registry1
- Holdout tier-2 (strat_holdout_dftlbl_gpu_20261128.sbatch): 4/4 full: LiF_020pct_registry0, LiF_020pct_registry2, LiF_030pct_registry0, LiF_030pct_registry2
- Metal bulk elastic ref (metal_bulk_elastic_ref_P40_v1_20261128_GPU.sbatch): Li & Ag INCAR_relax/KPOINTS_relax/POTCAR/POSCAR all present.
- Li3PO4 NEB packages: 2x1x1 and 2x2x1 each have initial/final/manifest.json/audit.json; generator+finalize scripts present.
- Fraction screen (fraction_screen_LiF_Li2O_P40_GPU.sbatch): screen_fraction_geometries_v2.py, CPU_parity.json, probe package (27 structures in geometries.extxyz + manifest), model packages portable_probe_v1 & fourphase_candidate_v2 all present.

## Verdict
All 7 GPU batches are input-complete and submission-ready at release. elastic sbatch BOM fixed (was the only readiness defect).

## Artifacts
- results/phase1_gpu_submit_readiness_20261128.json sha d00d434554195faa4614d2acbee4563406d11fc8da95d7c798c6bca273cc1d13
- elastic_conv_audit_v1_20261128_GPU.sbatch sha 04c1d34af869022fc7a571d03c40632fc94b21d8e7068d9a9e2a3729d2f13d5e (BOM stripped)
