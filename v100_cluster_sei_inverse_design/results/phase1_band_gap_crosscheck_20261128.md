# SEI phase-1 band-gap cross-check (method A vs method B)

A = occ>0.5 split (pilot product); B = NELECT band-index (n_occ=round(NELECT/2));
same 168 frozen-ion statics, final SCF eigenvalue blocks.

| phase | n | OK/WARN/FAIL | gap_A_med | gap_B_med | delta_med | delta_max_abs | pilot_json_delta |
|---|---|---|---|---|---|---|---|
| Ag2S | 24 | 24/0/0 | 1.081 | 1.081 | 0.00000 | 0.00000 | 0.00000 |
| AgF | 24 | 0/24/0 | 1.108 | -0.297 | -1.40430 | 1.42110 | 0.00000 |
| Li2O | 24 | 24/0/0 | 5.268 | 5.268 | 0.00000 | 0.00000 | 0.00000 |
| Li2S | 24 | 24/0/0 | 3.663 | 3.663 | 0.00000 | 0.00000 | 0.00000 |
| Li3N | 24 | 24/0/0 | 1.101 | 1.101 | 0.00000 | 0.00000 | 0.00000 |
| Li3PO4 | 24 | 24/0/0 | 5.962 | 5.962 | 0.00000 | 0.00000 | 0.00000 |
| LiF | 24 | 24/0/0 | 8.868 | 8.868 | 0.00000 | 0.00000 | 0.00000 |

Remaining issues:

- AgF: empirical occ>0.5 count [9, 10] != n_occ 9

pilot_json_delta = (gap_A_median) - (results/phase1_band_gap_pilot_20261128.json median).
Verdict OK = methods agree and no occupancy anomaly (VBM occ ~2.0, CBM occ ~0.0,
occ>0.5 count == n_occ for all k-points in the file).

