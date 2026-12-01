# DFT-label <-> holdout reconciliation (2026-11-28, v3 forensic)

## Conclusion
2026-11-10 DFT labels share composition and provenance with tier-1 holdout frames but are NOT exact geometry matches (label cell carries +13.0 A normal vacuum pad; aligned RMSD 1.2-2.7 A, max <=7.3 A). Treat all 6 tier-1 frames as requiring fresh single-point labels.

All 6 tier-1 holdout frames need fresh single-point labels (010pct_registry1, 040pct_registry1,
020pct_registry1, 030pct_registry1, 050pct_registry1, 060pct_registry1).

| case | in_tier1 | species | exact | alRMSD_A | alMax_A | cell13A | E(eV) | maxF eV/A | srcsha_ok |
|---|---|---|---|---|---|---|---|---|---|
| LiF_020pct_registry1 | True | True | False | 2.153176 | 6.721823 | True | -410.7724 | 4.596 | True |
| LiF_030pct_registry1 | True | True | False | 1.231326 | 3.245602 | True | -314.8229 | 4.593 | True |
| LiF_050pct_registry1 | True | True | False | 1.712426 | 4.016441 | True | -218.8753 | 4.586 | True |
| LiF_060pct_registry1 | True | True | False | 2.653104 | 7.316516 | True | -296.0372 | 4.590 | True |

Evidence: label POSCAR == bundle source POSCAR (sha); frame source_sha256 == manifest; only the normal cell axis differs by exactly +13.0000 A (vacuum pad); after rigid-translation + minimum-image alignment the residual per-atom RMSD stays O(1 A) -> different instantaneous MD rendering/snapshot, not an exact geometric duplicate.

Protocol (2026-11-10 labels): single-point NSW=0, EDIFF=1e-07, ENCUT=1050, GGA=Pe, ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False (see INCAR/KPOINTS recorded per case in json).