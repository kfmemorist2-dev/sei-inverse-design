# Phase-1 evidence matrix (pilot-level, 2026-11-28)

Elastic data = corrected 2026-11-06 frozen-ion pilots (mag 0.005/0.01, 5x5x5). K_VRH/G_VRH from Voigt-Reuss-Hill. Production admission pending elastic-convergence audit (GPU).

| phase | C_shape C44 | K GPa | G GPa | G/K | dC | bulk E0/atom eV | barrier eV | status |
|---|---|---|---|---|---|---|---|---|
| LiF | 61.051 | 68.66 | 48.02 | 0.6993 | 0.582 | -4.814348 | 0.65448 |  | production_admission_pending_k_and_vacuum_audits |
| Li2O | 56.702 | 81.54 | 69.12 | 0.8476 | 0.347 | -4.777837 | 0.291071,0.291979 |  | production_admission_pending_k_and_vacuum_audits |
| Li2S | 35.15 | 39.91 | 34.13 | 0.855 | 0.16 | -3.979658 | 0.305323 |  | production_admission_pending_k_and_vacuum_audits |
| Li3N | 17.569 | 55.51 | 38.26 | 0.6892 | 0.444 | -3.90726 | 0.0,0.009142,0.010579,0.636021 |  | production_admission_pending_k_and_vacuum_audits |
| Li3PO4 | 76.797 | 135.52 | 100.03 | 0.7381 | 0.829 | -6.297242 | - | staged_GPU_Li3PO4_NEB | production_admission_pending_k_and_vacuum_audits |
| Li2CO3 | - | - | - | - | - | - | - | excluded_no_C_PAW | not_applicable_yet |
| AgF | -2.406 | 61.21 | 0.23 | 0.0037 | 3.489 | -3.200273 | - | no_Li_vacancy_LVM_scope | not_applicable_yet |
| Ag2S | 15.165 | 54.92 | 20.81 | 0.3789 | 0.244 | -3.246551 | - | no_Li_vacancy_LVM_scope | not_applicable_yet |
| Li_bulk | - | - | - | - | - | - | - | Li_metal_reference_needed | reference_pending |
| Ag_bulk | - | - | - | - | - | - | - |  | Ag_surface ref recorded; surface-energy audit pending |