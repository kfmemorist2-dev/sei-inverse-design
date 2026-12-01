# Elastic corrected K/G recomputation (2026-11-28, corrected-VRH)

Archived results/phase1_elastic_corrected_20261128/elastic_corrected_20261128.json stored correct C
matrices but its K_VRH/G_VRH columns used a buggy Reuss shear formula (Gr missing the x15
numerator; factor-1/15 too low). Recomputed below from the stored C with standard
Voigt-Reuss-Hill (same formulas as evidence matrix voigt_vrh). C matrices unchanged.
vs evidence matrix (results/phase1_evidence_matrix_20261128.json phases[].K_VRH_GPa/G_VRH_GPa):
- all rows: max |dK|=0.2510 GPa, max |dG|=2.4240 GPa.
- matching 0.01-magnitude rows: max |dK|=0.0040 GPa, max |dG|=0.0050 GPa (agree to numerical precision).
- larger all-row maxima come only from the 0.005 rows (strain-magnitude noise; AgF G dominated by its C44<0 instability).

| phase | mag | C11 | C12 | C44 | K_VRH | G_VRH | G/K | vs evidence K | vs evidence G |
|---|---|---|---|---|---|---|---|---|---|
| Ag2S | 0.005 | 68.5 | 45.9 | 15.2 | 54.8 | 20.8 | 0.38 | 54.92 | 20.81 |
| Ag2S | 0.010 | 68.6 | 45.9 | 15.2 | 54.9 | 20.8 | 0.38 | 54.92 | 20.81 |
| AgF | 0.005 | 58.4 | 62.3 | -2.3 | 61.0 | -2.2 | -0.04 | 61.21 | 0.23 |
| AgF | 0.010 | 61.9 | 60.9 | -2.4 | 61.2 | 0.2 | 0.00 | 61.21 | 0.23 |
| Li2O | 0.005 | 204.9 | 19.5 | 56.4 | 81.4 | 68.9 | 0.85 | 81.54 | 69.12 |
| Li2O | 0.010 | 205.1 | 19.7 | 56.7 | 81.5 | 69.1 | 0.85 | 81.54 | 69.12 |
| Li2S | 0.005 | 83.6 | 18.3 | 35.2 | 40.0 | 34.1 | 0.85 | 39.91 | 34.13 |
| Li2S | 0.010 | 83.4 | 18.1 | 35.1 | 39.9 | 34.1 | 0.85 | 39.91 | 34.13 |
| Li3N | 0.005 | 140.1 | 20.0 | 17.5 | 55.3 | 38.2 | 0.69 | 55.51 | 38.26 |
| Li3N | 0.010 | 140.5 | 20.1 | 17.6 | 55.5 | 38.3 | 0.69 | 55.51 | 38.26 |
| Li3PO4 | 0.005 | 288.6 | 72.2 | 76.8 | 135.3 | 100.0 | 0.74 | 135.52 | 100.03 |
| Li3PO4 | 0.010 | 288.8 | 72.3 | 76.8 | 135.5 | 100.0 | 0.74 | 135.52 | 100.03 |
| LiF | 0.005 | 112.8 | 46.1 | 61.5 | 68.4 | 48.2 | 0.70 | 68.66 | 48.02 |
| LiF | 0.010 | 113.3 | 46.3 | 61.1 | 68.7 | 48.0 | 0.70 | 68.66 | 48.02 |

