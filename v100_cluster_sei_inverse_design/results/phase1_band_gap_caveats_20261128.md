# SEI phase-1 band-gap caveats (2026-11-28)

Source: pilot extraction (results/phase1_band_gap_pilot_20261128.json), method
cross-check A(occ>0.5) vs B(NELECT band-index) on the same 168 statics, plus direct
AgF OUTCAR occupation analysis.

| phase | gap_med(eV) | A/B delta_med | delta_max_abs | occ anomaly | usable |
|---|---|---|---|---|---|
| LiF | 8.868 | 0.0e+00 | 0.0e+00 | False | True |
| Li2O | 5.268 | 0.0e+00 | 0.0e+00 | False | True |
| Li2S | 3.663 | 0.0e+00 | 0.0e+00 | False | True |
| Li3N | 1.101 | 0.0e+00 | 0.0e+00 | False | True |
| Li3PO4 | 5.962 | 0.0e+00 | 0.0e+00 | False | True |
| Ag2S | 1.081 | 0.0e+00 | 0.0e+00 | False | True |
| AgF | 1.108 | -1.4e+00 | 1.4e+00 | True | False |

Caveats:

- **LiF**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **Li2O**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **Li2S**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **Li3N**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **Li3PO4**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **Ag2S**: methods A/B agree to 1e-5 eV across all 24 statics; no occupancy anomaly
- **AgF**: PBE band-overlap/near-metallic: conduction band 10 dips below E_F at Gamma (min E(10)-E_F = -0.390 eV over 24/24 statics); occ>0.5 "gap" is NOT a valid insulator gap; consistent with AgF C44<0 elastic-instability flag. Production audit must re-confirm (spectral function / metal-projected DOS).

Note: AgF gap value in the pilot table (1.108 eV) is retained only for
traceability; it is NOT used in insulation ranking (AgF already unscored due to
C44<0). PBE values underestimate absolute gaps; used for relative ranking only.

