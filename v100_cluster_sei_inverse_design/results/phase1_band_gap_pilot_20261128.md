# SEI phase-1 band-gap pilot (electronic insulation pillar)

Data: final SCF eigenvalue blocks of 24 frozen-ion elastic-pilot statics per phase
(2026-11-06, ENCUT=700, GGA=Pe, ISMEAR=0 SIGMA=0.05, ISPIN=1; k-mesh per phase).
Method: occ>0.5 split. gap_fundamental = min_k(CBM) - max_k(VBM).
PILOT (frozen-ion small cells); production gaps come from the 168-case elastic audit (GPU, after 12-01).

| phase | n | gap_median | gap_min | gap_max | spread | direct_min_med | metallic_any |
|---|---|---|---|---|---|---|---|
| Ag2S | 24 | 1.081 | 1.049 | 1.115 | 0.066 | 1.081 | False |
| AgF | 24 | 1.108 | 1.089 | 1.112 | 0.022 | 1.839 | False |
| Li2O | 24 | 5.268 | 5.191 | 5.285 | 0.094 | 5.268 | False |
| Li2S | 24 | 3.663 | 3.632 | 3.670 | 0.037 | 4.225 | False |
| Li3N | 24 | 1.101 | 1.048 | 1.157 | 0.108 | 1.285 | False |
| Li3PO4 | 24 | 5.962 | 5.873 | 6.048 | 0.175 | 6.045 | False |
| LiF | 24 | 8.868 | 8.781 | 8.961 | 0.180 | 8.868 | False |

Representative (strain_0.005_0_+1) details: 
- Ag2S: VBM=4.3884, CBM=5.4657, gap=1.0773 eV, E_fermi=4.6416 eV, OUTCAR sha=b9d91591383b560c657c7caeadc50aec423821d87f67e393f0fac9c5b80a697f
- AgF: VBM=2.5888, CBM=3.7006, gap=1.1118 eV, E_fermi=2.6431 eV, OUTCAR sha=50ee0ff540b2022572f3ac88b8d709cacd19aa879231d69a5a71201ab106b9a4
- Li2O: VBM=1.3153, CBM=6.5483, gap=5.233 eV, E_fermi=1.5847 eV, OUTCAR sha=132d56086c17935ad032544e69e0edd216a0bbdf2f35eb66db3c6b4b45f4e48d
- Li2S: VBM=1.3932, CBM=5.0604, gap=3.6672 eV, E_fermi=1.7374 eV, OUTCAR sha=65f82ae901c5f7fd9846bd183e00737bdee545b7c89cf7d7dd9c2a5102c4d0e6
- Li3N: VBM=1.3713, CBM=2.4603, gap=1.089 eV, E_fermi=1.6465 eV, OUTCAR sha=99cede7de1d2240b6cd7c8811035d40c18f0609afc053d90987f813d22e3db7c
- Li3PO4: VBM=1.2151, CBM=7.138, gap=5.9229 eV, E_fermi=1.428 eV, OUTCAR sha=b49fe5c884214a570191309de3d25bc45266d51353a7c6cdf83d3197c9baacc4
- LiF: VBM=-1.1841, CBM=7.6465, gap=8.8306 eV, E_fermi=-0.8214 eV, OUTCAR sha=6d727d1e9f47245d282629eb39077ac94bd7c502708c0bcd0af3f3e29758331e

Notes: metallic_any = any of the 24 strain statics shows occupation band-crossing / missing CBM.
These gaps are PBE-GGA values (systematically underestimate experiments); used only for relative
insulation ranking within the phase-1 candidate set, to be re-derived from the elastic-audit
singles (production) and cross-checked against HSE06 where available.

