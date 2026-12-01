# SEI phase-1 band-gap caveats (production v2)

Source: results/phase1_band_gap_v2_pilot_crossval_20261128.json
Rule: usable = parsed data AND zero cb_below_fermi statics AND a method-B median gap.

| phase | gap_B_median | delta_AB_median | n_statics | n_cb_below_fermi | occupancy_anomaly | usable |
|---|---|---|---|---|---|---|
| Ag2S | 1.0811 | 0.0 | 24 | 0 | False | True |
| AgF | -0.2974 | -1.4043 | 24 | 24 | True | False |
| Li2O | 5.2681 | 0.0 | 24 | 0 | False | True |
| Li2S | 3.6627 | 0.0 | 24 | 0 | False | True |
| Li3N | 1.1014 | 0.0 | 24 | 0 | False | True |
| Li3PO4 | 5.9618 | 0.0 | 24 | 0 | False | True |
| LiF | 8.8678 | 0.0 | 24 | 0 | False | True |

Notes: AgF-style cb_below_fermi = method-B conduction band below E_F at any k.
PBE-GGA values; used only for relative insulation ranking; HSE06 cross-check pending.

