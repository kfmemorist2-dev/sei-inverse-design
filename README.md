# Multiscale Inverse Design of Lithium-Metal Solid Electrolyte Interphases (SEI)

Open-source reproducibility repository containing all crystal/interface lattice structures, DFT workflow generators and raw-output auditors, periodic Master-Equation ion-transport solvers, 3D `64^3` GPU FVM/FEM polycrystalline continuum mechanics & debonding solvers, the closed-loop Inverse SEI Generation Network, and stoichiometric/moisture-gated MILP retrosynthesis tools.

## Companion Full Unfiltered Raw DFT & MD Open Datasets (Zenodo)
All unfiltered raw VASP calculation inputs, lattice structures, and outputs accumulated across the full calculation campaign (`5,468` VASP calculation directories across main + P40 GPU clusters: `INCAR`, `KPOINTS`, `POSCAR`, `CONTCAR`, `OUTCAR`, `vasprun.xml`, `OSZICAR`, `XDATCAR`, `DOSCAR`, `EIGENVAL`, and complete `POTCAR` `TITEL`/`ENMAX`/`ZVAL`/`SHA-256` provenance manifests, with proprietary `POTCAR` pseudopotential bodies excluded per VASP license) together with the electrolyte solvation molecular dynamics (MD) datasets are archived in full on Zenodo.

## Repository Structure
- `structures/` — All `171` standardized ordered `.cif` crystal structures (`192` raw catalog structures across `36` formulas), heterophase interface supercells, and equilibrated electrolyte MD coordinate snapshots (`LiFSI/DME` and `LiPF6/EC-DMC`).
- `data/` — Sanitized `sei_crystal_phases.sqlite` (`557` raw-audited property observations), CSV summary tables, all `12` multi-GPU `64^3` V100 multiphysics shards (`>1,950` 3D PDE solves), and standalone interactive 3D WebGL viewers (`.html`).
- `src/` & `scripts/` — Core DFT input preparation, strict VASP raw-output auditors, `periodic_kinetic_network.py` (`3x3` non-Bravais diffusivity tensors), `gpu_3d_composite_multiphysics.py` (`64^3` FVM conduction + periodic brick FEM elasticity + heterophase peel tractions), V100 Wave 1–4 drivers, Blinn-Phong 3D lattice/MD renderer, and publication figure generators.
- `retrosynthesis/` — `route_milp.py`, `retro_lp.py`, `route_inventory.py`, and `analyze_gassing_water_and_channel_survival.py` (`<=10 ppm H2O` trace-moisture/HF channel survival).
- `tests/` — Automated regression suite (`167` unit tests).
