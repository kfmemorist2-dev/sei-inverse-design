# Phase-1 multi-objective screening (PILOT, 2026-11-28)

Label: pilot_20261128 | input: results/phase1_evidence_matrix_20261128.json (pilot K/G, 
corrected-VRH formulas; elastic C from 2026-11-06 frozen-ion pilots).

**PILOT ONLY**: ranked by assumed weights to exercise the pipeline; NOT a verified
production ranking. Weights: stiffness_K=0.30, ductility(K/G)=0.20, transport(1/Ea)=0.30,
insulation=0.20 (active when band gaps present). Normalization min-max over the scored set.
| phase | K | G | E_young | G/K | K/G | Ea_min(eV) | gap(eV) | elastic | scored | pilot_score |
|---|---|---|---|---|---|---|---|---|---|---|
| Li3N | 55.51 | 38.26 | 93.34 | 0.689 | 1.45 | 0.000 | 1.10 | ok | yes | 0.6124 |
| LiF | 68.66 | 48.02 | 116.83 | 0.699 | 1.43 | 0.654 | 8.87 | ok | yes | 0.5922 |
| Li2O | 81.54 | 69.12 | 161.68 | 0.848 | 1.18 | 0.291 | 5.27 | ok | yes | 0.5812 |
| Li2S | 39.91 | 34.13 | 79.68 | 0.855 | 1.17 | 0.305 | 3.66 | ok | yes | 0.2260 |
| Ag2S | 54.92 | 20.81 | 55.43 | 0.379 | 2.64 | -- | 1.08 | ok | no | -- |
| AgF | 61.21 | 0.23 | 0.69 | 0.004 | 266.13 | -- | -- | AgF_C44_negative | no | -- |
| Ag_bulk | -- | -- | -- | -- | -- | -- | -- | missing | no | -- |
| Li2CO3 | -- | -- | -- | -- | -- | -- | -- | missing | no | -- |
| Li3PO4 | 135.52 | 100.03 | 240.84 | 0.738 | 1.35 | -- | 5.96 | ok | no | -- |
| Li_bulk | -- | -- | -- | -- | -- | -- | -- | missing | no | -- |

Cross-note barriers (displayed, NOT scored until consolidated):

- Li2S: 0.305 eV (provenance: V100 job 511 consolidation (2026-11-27), not yet in evidence matrix)

Gap caveats (insulation) applied from results/phase1_band_gap_caveats_20261128.json:

- AgF: gap not usable -> PBE band-overlap/near-metallic: conduction band 10 dips below E_F at Gamma (min E(10)-E_F = -0.390 eV over 24/24 statics); occ>0.5 "gap" is NOT a valid insulator gap; consistent with AgF C44<0 elastic-instability flag. Production audit must re-confirm (spectral function / metal-projected DOS).

Notes: AgF C44<0 -> elastically unstable; Li2CO3 excluded (no C PAW); Li/Ag bulk refs pending;
band gaps (electronic insulation): pilot PBE-GGA from frozen-ion statics (median over 24 strains, see results/phase1_band_gap_pilot_20261128.md); production re-extraction pending; multiphase topology (LiF|Li2S, LiF|Li2O)
reported separately in results/phase1_topology_fraction_analysis_*_20261128.

## Admission gates before this can become the production candidate set

- [ ] elastic k-mesh convergence audit (168 cases, GPU)
- [ ] AgF C44<0 stability resolution (audit)
- [ ] Li3PO4 Li-vacancy NEB barrier (GPU)
- [ ] Li2S barrier re-consolidation (V100 cross-note 0.305 eV)
- [ ] Li/Ag bulk elastic references (GPU)
- [ ] production band-gap re-extraction from elastic-audit singles (168 cases, GPU); pilot gap from frozen-ion statics done 2026-11-28
- [ ] fraction model screening (3 models, GPU)
- [ ] 10-frame holdout DFT labels (GPU)
