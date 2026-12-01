# Phase-1 elastic corrected re-analysis (2026-11-28, P40 CPU/Slurm)

Source: frozen-ion DFT elastic pilots of 2026-11-06 (raw OUTCARs, archived, sha256 recorded).
Fix: original parser placed shear entries at wrong positions (strain order vs VASP stress line order); columns remapped to Voigt order and symmetrized. Scope: re-analysis only - k-point/SCF convergence audit still required before production admission. No new DFT computed.

| phase | mag | C11 | C22 | C33 | C44 | C55 | C66 | asym_raw | asym_voigt | dC(011-005) | K | G |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ag2S | 0.005 | 68.5 | 98.3 | 95.8 | 15.2 | 24.4 | 28.9 | 28.929 | 0.387 | 0.2438 | 54.8 | 12.2 |
| Ag2S | 0.010 | 68.6 | 98.5 | 96.0 | 15.2 | 24.4 | 28.9 | 28.936 | 0.349 | 0.2438 | 54.9 | 12.2 |
| AgF | 0.005 | 58.4 | 58.4 | 58.4 | -2.3 | -2.3 | -2.3 | 2.344 | 0.065 | 3.4894 | 61.0 | -1.2 |
| AgF | 0.010 | 61.9 | 61.8 | 61.8 | -2.4 | -2.4 | -2.4 | 2.406 | 0.047 | 3.4894 | 61.2 | -0.6 |
| Li2O | 0.005 | 204.9 | 205.0 | 205.1 | 56.4 | 56.4 | 56.4 | 56.358 | 0.114 | 0.3473 | 81.4 | 37.7 |
| Li2O | 0.010 | 205.1 | 205.1 | 205.1 | 56.7 | 56.7 | 56.7 | 56.702 | 0.013 | 0.3473 | 81.5 | 37.8 |
| Li2S | 0.005 | 83.6 | 83.4 | 83.4 | 35.2 | 35.2 | 35.2 | 35.184 | 0.198 | 0.1598 | 40.0 | 18.2 |
| Li2S | 0.010 | 83.4 | 83.4 | 83.5 | 35.1 | 35.1 | 35.2 | 35.159 | 0.075 | 0.1598 | 39.9 | 18.2 |
| Li3N | 0.005 | 140.1 | 140.1 | 149.3 | 17.5 | 17.6 | 60.0 | 60.017 | 0.227 | 0.4437 | 55.3 | 23.7 |
| Li3N | 0.010 | 140.5 | 140.5 | 149.7 | 17.6 | 17.6 | 60.1 | 60.072 | 0.161 | 0.4437 | 55.5 | 23.8 |
| Li3PO4 | 0.005 | 288.6 | 293.3 | 312.0 | 76.8 | 81.2 | 108.8 | 108.800 | 0.846 | 0.8285 | 135.3 | 54.3 |
| Li3PO4 | 0.010 | 288.8 | 293.5 | 312.9 | 76.8 | 81.1 | 108.8 | 108.812 | 0.489 | 0.8285 | 135.5 | 54.4 |
| LiF | 0.005 | 112.8 | 113.0 | 113.0 | 61.5 | 61.5 | 61.5 | 61.538 | 0.275 | 0.582 | 68.4 | 26.7 |
| LiF | 0.010 | 113.3 | 113.5 | 113.4 | 61.1 | 61.1 | 61.0 | 61.055 | 0.164 | 0.582 | 68.7 | 26.6 |

Reading: `asym_voigt` ~ 0 means the corrected matrix is self-consistent; `dC(011-005)` estimates strain-linearity noise; diagonal Cij vs k-mesh/SCF audit pending.
