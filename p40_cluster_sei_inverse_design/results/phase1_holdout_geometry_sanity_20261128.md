# Holdout / NEB geometry + electron pre-flight (2026-11-28, CPU no-VASP)

Created 2026-11-27T21:17:18Z. Static check of all staged single-point frames and Li3PO4 NEB endpoints before GPU release (~2026-12-01 06:35 UTC). min_d via ASE NeighborList (PBC). Non-negotiable gate: no pair < 1.0 A. electrons = composition-weighted ZVAL sum (Li_sv=3, S=6, F=7; POTCAR sha 7082b6a470cc...).

## Holdout tier-1 (6) & tier-2 (4)

| frame | n_atom | formula | vol A3 | c (A) | min_d A | <1.0A | 1.0-1.5A | electrons | species_zval |
|---|---|---|---|---|---|---|---|---|---|
| LiF_010pct_registry1 | 176 | F16Li112S48 | 2538.0 | 108.8 | 2.031 | 0 | 0 | 736 | Li=3,S=6,F=7 |
| LiF_020pct_registry1 | 98 | F16Li60S22 | 1315.4 | 56.4 | 2.031 | 0 | 0 | 424 | Li=3,S=6,F=7 |
| LiF_030pct_registry1 | 74 | F16Li44S14 | 939.2 | 40.2 | 2.031 | 0 | 0 | 328 | Li=3,S=6,F=7 |
| LiF_040pct_registry1 | 118 | F32Li68S18 | 1395.4 | 59.8 | 2.031 | 0 | 0 | 536 | Li=3,S=6,F=7 |
| LiF_050pct_registry1 | 50 | F16Li28S6 | 563.0 | 24.1 | 2.031 | 0 | 0 | 232 | Li=3,S=6,F=7 |
| LiF_060pct_registry1 | 66 | F24Li36S6 | 697.1 | 29.9 | 2.031 | 0 | 0 | 312 | Li=3,S=6,F=7 |
| LiF_020pct_registry0 | 98 | F16Li60S22 | 1315.4 | 56.4 | 2.031 | 0 | 0 | 424 | Li=3,S=6,F=7 |
| LiF_030pct_registry0 | 74 | F16Li44S14 | 939.2 | 40.2 | 2.031 | 0 | 0 | 328 | Li=3,S=6,F=7 |
| LiF_020pct_registry2 | 98 | F16Li60S22 | 1315.4 | 56.4 | 2.031 | 0 | 0 | 424 | Li=3,S=6,F=7 |
| LiF_030pct_registry2 | 74 | F16Li44S14 | 939.2 | 40.2 | 2.031 | 0 | 0 | 328 | Li=3,S=6,F=7 |

## Li3PO4 NEB endpoints (P40_v1 2x1x1, P40_v1_2x2x1)

| pkg | tag | n_atom | formula | min_d A | <1.0A | POSCAR16 |
|---|---|---|---|---|---|---|
| 2x1x1 | initial | 31 | Li11O16P4 | 1.557 | 0 | a70fb0cce56c0c77 |
| 2x1x1 | final | 31 | Li11O16P4 | 1.557 | 0 | 9c5007d663f0cd99 |
| 2x2x1 | initial | 63 | Li23O32P8 | 1.557 | 0 | 18436a4de54e5a33 |
| 2x2x1 | final | 63 | Li23O32P8 | 1.557 | 0 | 4775f1daca662851 |

## Verdict
- All 10 holdout frames pass: no pair < 1.0 A; min_d 2.031 A (uniform Li-F nearest registry contact); cell c spans 24-109 A by fraction; POTCAR species set F/Li/S with zval 7/3/6; electrons_total (neutral) e.g. F16Li112S48=736, F16Li60S22=424, F16Li44S14=328, F32Li68S18=536, F16Li28S6=232, F24Li36S6=312.
- NEB endpoints pass: 2x1x1 = Li11O16P4 (31 atoms), 2x2x1 = Li23O32P8 (63 atoms); min_d 1.557 A (= P-O bond; no clash); initial/final are vacancy-site variants (identical formula, differing POSCAR hash). NELECT=150 fixed in NEB INCAR for the charged/hybrid protocol.
- Electron bookkeeping consistent; no geometry clash found.

## Artifact
- results/phase1_holdout_geometry_sanity_20261128.json
