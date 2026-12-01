# SEI phase-1 band-gap production extractor v2 (electronic insulation pillar)

Layout: pilot (root <P40_SERVER_ROOT>/sei_inverse_design/deployment)
Method: primary gap = method B (NELECT band-index); method A (occ>0.5) recorded;
near-metallic flag cb_below_fermi = min_k E(CBM_B)-E_F < 0 (AgF-like detection).
Purely empirical OUTCAR parsing; no literature substitution.

| phase | mesh | n | parsed_ok | verdict_OK | gap_B_median | gap_B_spread | gap_A_median | delta_AB_median | n_cb_below_fermi |
|---|---|---|---|---|---|---|---|---|---|
| Ag2S | -- | 24 | 24 | 24 | 1.0811 | 0.0658 | 1.0811 | 0.00000 | 0 |
| AgF | -- | 24 | 24 | 0 | -0.2974 | 0.0414 | 1.1077 | -1.40430 | 24 |
| Li2O | -- | 24 | 24 | 24 | 5.2681 | 0.0938 | 5.2681 | 0.00000 | 0 |
| Li2S | -- | 24 | 24 | 24 | 3.6627 | 0.0374 | 3.6627 | 0.00000 | 0 |
| Li3N | -- | 24 | 24 | 24 | 1.1014 | 0.1081 | 1.1014 | 0.00000 | 0 |
| Li3PO4 | -- | 24 | 24 | 24 | 5.9618 | 0.1751 | 5.9618 | 0.00000 | 0 |
| LiF | -- | 24 | 24 | 24 | 8.8678 | 0.1796 | 8.8678 | 0.00000 | 0 |

v1 validation (sha-matched vs results/phase1_band_gap_pilot_20261128.json):
- Ag2S: matched 24, max |gapA-v1| = 0.0 eV
- AgF: matched 24, max |gapA-v1| = 0.0 eV
- Li2O: matched 24, max |gapA-v1| = 0.0 eV
- Li2S: matched 24, max |gapA-v1| = 0.0 eV
- Li3N: matched 24, max |gapA-v1| = 0.0 eV
- Li3PO4: matched 24, max |gapA-v1| = 0.0 eV
- LiF: matched 24, max |gapA-v1| = 0.0 eV

Notes: verdict OK = parsed with no issues; NEAR_METALLIC = method-B conduction band dips
below E_F at some k (insulation gap NOT usable, cf. AgF caveat); +WARN = non-fatal parsing
or occupancy warnings. Production run = audit layout after the GPU elastic audit (12-01).
Pilot-PBE-GGA values systematically underestimate experiments; used only for relative
insulation ranking, to be cross-checked against HSE06 where available.

