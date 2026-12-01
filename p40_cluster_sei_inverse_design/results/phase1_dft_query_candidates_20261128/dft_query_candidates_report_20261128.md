# Phase-1 DFT-query candidate report (2026-11-28, P40 CPU/Slurm)

Source: `<P40_SERVER_ROOT>/sei_inverse_design/queue/fraction_model_screening_three_models_P40_v1_20261110/result.json` (three-model screening, 2026-11-10).
Geometry source: `<P40_SERVER_ROOT>/sei_inverse_design/deployment/periodic_fraction_probe_v1/geometries.extxyz` (sha256 `9df47fd961403c50...`, verified against probe_manifest).

**Honesty scope**: inter-model interface-force MAE only ranks DFT-query priority. It is not a calibrated error, not a property ranking, and admits no production MD/SEI candidate (`DFT_labels=0`, `production_MD_admitted=false`).

## Ranking (27 frames, descending disagreement)

| rank | frame | case | registry | targetF | actualF | atoms | meanMAE | f-bf | f-fp | bf-fp | worst |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | LiF_010pct_registry1 | 1 | 0.10 | 0.108 | 176 | 0.0253 | 0.0155 | 0.0355 | 0.0248 | 0.0355 |
| 2 | 7 | LiF_030pct_registry1 | 1 | 0.30 | 0.293 | 74 | 0.0253 | 0.0155 | 0.0355 | 0.0248 | 0.0355 |
| 3 | 4 | LiF_020pct_registry1 | 1 | 0.20 | 0.208 | 98 | 0.0253 | 0.0155 | 0.0355 | 0.0248 | 0.0355 |
| 4 | 13 | LiF_050pct_registry1 | 1 | 0.50 | 0.491 | 50 | 0.0252 | 0.0153 | 0.0355 | 0.0248 | 0.0355 |
| 5 | 16 | LiF_060pct_registry1 | 1 | 0.60 | 0.592 | 66 | 0.0244 | 0.0150 | 0.0329 | 0.0254 | 0.0329 |
| 6 | 10 | LiF_040pct_registry1 | 1 | 0.40 | 0.392 | 118 | 0.0244 | 0.0161 | 0.0318 | 0.0252 | 0.0318 |
| 7 | 22 | LiF_080pct_registry1 | 1 | 0.80 | 0.794 | 146 | 0.0243 | 0.0159 | 0.0318 | 0.0252 | 0.0318 |
| 8 | 19 | LiF_070pct_registry1 | 1 | 0.70 | 0.707 | 98 | 0.0243 | 0.0159 | 0.0318 | 0.0252 | 0.0318 |
| 9 | 25 | LiF_090pct_registry1 | 1 | 0.90 | 0.891 | 290 | 0.0243 | 0.0159 | 0.0318 | 0.0252 | 0.0318 |
| 10 | 6 | LiF_030pct_registry0 | 0 | 0.30 | 0.293 | 74 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 11 | 0 | LiF_010pct_registry0 | 0 | 0.10 | 0.108 | 176 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 12 | 3 | LiF_020pct_registry0 | 0 | 0.20 | 0.208 | 98 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 13 | 8 | LiF_030pct_registry2 | 2 | 0.30 | 0.293 | 74 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 14 | 2 | LiF_010pct_registry2 | 2 | 0.10 | 0.108 | 176 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 15 | 5 | LiF_020pct_registry2 | 2 | 0.20 | 0.208 | 98 | 0.0162 | 0.0139 | 0.0213 | 0.0133 | 0.0213 |
| 16 | 12 | LiF_050pct_registry0 | 0 | 0.50 | 0.491 | 50 | 0.0161 | 0.0138 | 0.0213 | 0.0133 | 0.0213 |
| 17 | 14 | LiF_050pct_registry2 | 2 | 0.50 | 0.491 | 50 | 0.0161 | 0.0138 | 0.0213 | 0.0133 | 0.0213 |
| 18 | 11 | LiF_040pct_registry2 | 2 | 0.40 | 0.392 | 118 | 0.0159 | 0.0152 | 0.0183 | 0.0141 | 0.0183 |
| 19 | 17 | LiF_060pct_registry2 | 2 | 0.60 | 0.592 | 66 | 0.0159 | 0.0143 | 0.0192 | 0.0142 | 0.0192 |
| 20 | 9 | LiF_040pct_registry0 | 0 | 0.40 | 0.392 | 118 | 0.0159 | 0.0152 | 0.0183 | 0.0141 | 0.0183 |
| 21 | 15 | LiF_060pct_registry0 | 0 | 0.60 | 0.592 | 66 | 0.0159 | 0.0142 | 0.0192 | 0.0142 | 0.0192 |
| 22 | 26 | LiF_090pct_registry2 | 2 | 0.90 | 0.891 | 290 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |
| 23 | 23 | LiF_080pct_registry2 | 2 | 0.80 | 0.794 | 146 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |
| 24 | 20 | LiF_070pct_registry2 | 2 | 0.70 | 0.707 | 98 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |
| 25 | 21 | LiF_080pct_registry0 | 0 | 0.80 | 0.794 | 146 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |
| 26 | 18 | LiF_070pct_registry0 | 0 | 0.70 | 0.707 | 98 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |
| 27 | 24 | LiF_090pct_registry0 | 0 | 0.90 | 0.891 | 290 | 0.0158 | 0.0151 | 0.0183 | 0.0141 | 0.0183 |

## Tier-1 DFT-query holdout (top-6 by disagreement)

- `LiF_010pct_registry1` (frame 1, registry 1, F=0.10, 176 atoms, mean MAE 0.0253 eV/A, worst pair 0.0355 eV/A)
- `LiF_030pct_registry1` (frame 7, registry 1, F=0.30, 74 atoms, mean MAE 0.0253 eV/A, worst pair 0.0355 eV/A)
- `LiF_020pct_registry1` (frame 4, registry 1, F=0.20, 98 atoms, mean MAE 0.0253 eV/A, worst pair 0.0355 eV/A)
- `LiF_050pct_registry1` (frame 13, registry 1, F=0.50, 50 atoms, mean MAE 0.0252 eV/A, worst pair 0.0355 eV/A)
- `LiF_060pct_registry1` (frame 16, registry 1, F=0.60, 66 atoms, mean MAE 0.0244 eV/A, worst pair 0.0329 eV/A)
- `LiF_040pct_registry1` (frame 10, registry 1, F=0.40, 118 atoms, mean MAE 0.0244 eV/A, worst pair 0.0318 eV/A)

## Stratified (top-2 per registry)

- `LiF_030pct_registry0` (registry 0, 74 atoms, mean MAE 0.0162 eV/A)
- `LiF_020pct_registry0` (registry 0, 98 atoms, mean MAE 0.0162 eV/A)
- `LiF_030pct_registry1` (registry 1, 74 atoms, mean MAE 0.0253 eV/A)
- `LiF_020pct_registry1` (registry 1, 98 atoms, mean MAE 0.0253 eV/A)
- `LiF_030pct_registry2` (registry 2, 74 atoms, mean MAE 0.0162 eV/A)
- `LiF_020pct_registry2` (registry 2, 98 atoms, mean MAE 0.0162 eV/A)

## Observations

- Registry1 frames dominate the high-disagreement tail: mean 0.0243-0.0253 eV/A vs 0.0158-0.0162 eV/A for registry0/registry2.
- The largest pair gap is foundation-vs-fourphase_candidate on registry1 (~0.032-0.036 eV/A MAE, max force gap ~0.30 eV/A on LiF_010pct_registry1).
- Free-energy/atom-count tradeoff: tier-1 spans 50-176 atoms (LiF_050pct_registry1 = 50 atoms is the cheapest high-disagreement frame).

## Integrity

- `source_geometry_sha256`: 9df47fd961403c5069c1b58e0d75bc05391ba61f8b26191ef0b22a804eb8aadc (matches probe_manifest).
- `source_result_json_sha256`: 6793291e58a7870bd30df4010c76c5e21b4849c14f1d754d8c605602520e4327
- `holdout_geometry_sha256`: a45b62bb64884fdb0553ee4dabd52298c87bc977aa1c782abddf8282fdfe4ffb (6 tier-1 frames)

## Next step

- When P40 GPUs free (~2026-12-01), submit VASP single-point DFT labels for the tier-1 holdout via Slurm GPU sbatch; barriers/conductivity remain unclaimed until then.
