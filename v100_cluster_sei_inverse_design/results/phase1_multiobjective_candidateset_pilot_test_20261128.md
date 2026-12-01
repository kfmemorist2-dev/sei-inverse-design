# Phase-1 multi-objective candidate set (pilot_20261128)

Verdict: PILOT-LEVEL candidate set (not production-verified; gates pending 8)

Admission (all axes available + elastic ok + gap usable >= 1.0 eV)
| rank | phase | score | K GPa | G GPa | K/G | Ea eV | gap eV | insulation |
|---|---|---|---|---|---|---|---|---|
| 1 | Li3N | 0.6124 | 55.51 | 38.26 | 1.4509 | 0.0 | 1.1014 | 0.0 |
| 2 | LiF | 0.5922 | 68.66 | 48.02 | 1.4298 | 0.65448 | 8.8678 | 1.0 |
| 3 | Li2O | 0.5812 | 81.54 | 69.12 | 1.1797 | 0.291071 | 5.2681 | 0.5365 |
| 4 | Li2S | 0.2260 | 39.91 | 34.13 | 1.1694 | 0.305323 | 3.6627 | 0.3298 |

## Topology LiF_Li2S (LiF|Li2S)
dcuts: [2.8, 3.2] | frames aggregated over registries per target fraction
| frac | iface | contact3.2 /A2 | contact2.8 /A2 | ph0 cov | ph1 cov | ph0 dom | ph1 dom | percolating |
|---|---|---|---|---|---|---|---|---|
| 0.10 | 0.2045 | 0.814216 | 0.342828 | 0.0924 | 0.8708 | 1.0 | 1.0 | yes |
| 0.20 | 0.3673 | 0.771362 | 0.342828 | 0.1783 | 0.7507 | 1.0 | 1.0 | yes |
| 0.30 | 0.4865 | 0.771362 | 0.342828 | 0.2498 | 0.6508 | 1.0 | 1.0 | yes |
| 0.40 | 0.3051 | 0.771362 | 0.342828 | 0.3602 | 0.5729 | 1.0 | 1.0 | yes |
| 0.50 | 0.7200 | 0.814216 | 0.342828 | 0.4167 | 0.4176 | 1.0 | 1.0 | yes |
| 0.60 | 0.5455 | 0.814216 | 0.342828 | 0.5288 | 0.3373 | 1.0 | 1.0 | yes |
| 0.70 | 0.3673 | 0.814216 | 0.342828 | 0.6597 | 0.2436 | 1.0 | 1.0 | yes |
| 0.80 | 0.2466 | 0.771362 | 0.342828 | 0.7598 | 0.1719 | 1.0 | 1.0 | yes |
| 0.90 | 0.1241 | 0.771362 | 0.342828 | 0.8724 | 0.0913 | 1.0 | 1.0 | yes |

## Topology LiF_Li2O (LiF|Li2O)
dcuts: [2.8, 3.2] | frames aggregated over registries per target fraction
| frac | iface | contact3.2 /A2 | contact2.8 /A2 | ph0 cov | ph1 cov | ph0 dom | ph1 dom | percolating |
|---|---|---|---|---|---|---|---|---|
| 0.10 | 0.2045 | 0.814216 | 0.342828 | 0.0924 | 0.8708 | 1.0 | 1.0 | yes |
| 0.20 | 0.3673 | 0.771362 | 0.342828 | 0.1783 | 0.7507 | 1.0 | 1.0 | yes |
| 0.30 | 0.4865 | 0.771362 | 0.342828 | 0.2498 | 0.6508 | 1.0 | 1.0 | yes |
| 0.40 | 0.3051 | 0.771362 | 0.342828 | 0.3602 | 0.5729 | 1.0 | 1.0 | yes |
| 0.50 | 0.7200 | 0.814216 | 0.342828 | 0.4167 | 0.4176 | 1.0 | 1.0 | yes |
| 0.60 | 0.5455 | 0.814216 | 0.342828 | 0.5288 | 0.3373 | 1.0 | 1.0 | yes |
| 0.70 | 0.3673 | 0.814216 | 0.342828 | 0.6597 | 0.2436 | 1.0 | 1.0 | yes |
| 0.80 | 0.2466 | 0.771362 | 0.342828 | 0.7598 | 0.1719 | 1.0 | 1.0 | yes |
| 0.90 | 0.1241 | 0.771362 | 0.342828 | 0.8724 | 0.0913 | 1.0 | 1.0 | yes |

Admission gates:
- [ ] elastic k-mesh convergence audit (168 cases, GPU)
- [ ] AgF C44<0 stability resolution (audit)
- [ ] Li3PO4 Li-vacancy NEB barrier (GPU)
- [ ] Li2S barrier re-consolidation (V100 cross-note 0.305 eV)
- [ ] Li/Ag bulk elastic references (GPU)
- [ ] production band-gap re-extraction from elastic-audit singles (168 cases, GPU); pilot gap from frozen-ion statics done 2026-11-28
- [ ] fraction model screening (3 models, GPU)
- [ ] 10-frame holdout DFT labels (GPU)
