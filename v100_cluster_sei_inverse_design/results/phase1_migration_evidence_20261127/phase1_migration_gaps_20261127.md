# Phase-1 Li-vacancy migration / contact evidence (2026-11-27, P40 CPU/Slurm)

Per-phase migration barrier availability (from parsed result.jsons; values are raw-recorded, production not admitted):

- LiF: forward=0.6544800500000179 eV reverse=0.6544800500000179 eV converged=True job=LiF_tight_seeded_NEB_P40_v1_20261107
- Li2O: forward=0.29197917000000473 eV reverse=0.291947669999999 eV converged=True job=Li2O_charged_NEB_P40_v1_20261105
- Li2O: forward=0.2910710000000023 eV reverse=0.2910712999999987 eV converged=True job=Li2O_strict_parent_NEB_P40_v1_20261107
- Li2S: forward=0.30532307000004266 eV reverse=0.3053787400000374 eV converged=True job=Li2S_size_NEB_V100_v2_20261105 (V100 3x3x3 VLi-1, NELECT=322, ENCUT=750, kmesh 3x3x3, finished 2026-11-07T20:27:14Z; result json sha b2fba3a2708028c920634deef6de8ea39e1af67f034f3a92e9fbd52e9962db30)
- Li3N: forward=0.010579409999991185 eV reverse=0.010600299999993013 eV converged=True job=Li3N_basal_NEB_P40_v1_20261105
- Li3N: forward=0.00914226999999812 eV reverse=0.009163159999999948 eV converged=True job=Li3N_basal_tight_NEB_P40_v1_20261105
- Li3N: forward=0.6360206800000014 eV reverse=0.6360206800000014 eV converged=True job=Li3N_direct_vertical_NEB_P40_v1_20261105
- Li3PO4: NO recorded migration barrier.
- Li2CO3: NO recorded migration barrier.
- AgF: NO recorded migration barrier.
- Ag2S: NO recorded migration barrier.

Notes:
- Tables derive from raw result.json/checkpoint ledgers only; no new DFT.
- Li2CO3 unavailable (no C PAW). Li3PO4/AgF/Ag2S barrier evidence absent so far.
- M4 includes Li/Ag surface references, surface-energy pilot, and interface-validation batches; contact *stability* production admission pending k/vacuum audits.- Li2S (V100, Li2S_size_NEB_V100_v2_20261105): forward=0.30532307000004266 eV reverse=0.3053787400000374 eV converged=True (cross-server note appended 2026-11-27).
