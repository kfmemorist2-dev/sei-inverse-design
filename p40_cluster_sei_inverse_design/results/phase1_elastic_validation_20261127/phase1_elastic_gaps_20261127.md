# Phase-1 DFT elastic validation consolidation (2026-11-27, P40 CPU/Slurm)

Phases with parsed DFT elastic pilot evidence: ['Ag2S_DFT_elastic_pilot_P40_v1_20261106', 'AgF_DFT_elastic_pilot_P40_v1_20261106', 'Li2O_DFT_elastic_pilot_P40_v1_20261106', 'Li2S_DFT_elastic_pilot_P40_v1_20261106', 'Li3N_DFT_elastic_pilot_P40_v1_20261106', 'Li3PO4_DFT_elastic_pilot_P40_v1_20261106', 'LiF_DFT_elastic_pilot_P40_v1_20261106']

- Ag2S_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=28.9
- AgF_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=2.41
- Li2O_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=56.7
- Li2S_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=35.2
- Li3N_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=60.1
- Li3PO4_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=109
- LiF_DFT_elastic_pilot_P40_v1_20261106: 2 pilot entries, 2 with C_raw_GPa, max_asymmetry_GPa=0.275

Notes:
- Frozen-ion DFT elastic pilots from 2026-11-06 rounds; production elastic validation (k-point/strain convergence, full Cij) not yet admitted for any phase.
- Li2CO3 has no DFT elastic pilot (C PAW unavailable).
- All values parsed from raw result.json files; archives verified by sha256 where present.