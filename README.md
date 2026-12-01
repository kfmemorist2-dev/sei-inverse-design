# SEI Inverse Design — Complete Source Code, DFT/MD Calculation Workflows, Multiphysics Solvers & Inverse Inference Network

**GitHub Account:** [`kfmemorist2-dev`](https://github.com/kfmemorist2-dev)  
**Companion Full Raw Datasets:** Hosted on **Zenodo** (open-access categorized raw VASP DFT, 3D multiphysics, inverse candidate, and electrolyte MD archives).

## Overview
This repository hosts **all source codes, calculation drivers, parameter extraction routines, validation suites, 3D continuum multiphysics solvers, inverse inference/generation network implementations, stoichiometric MILP retrosynthesis tools, crystal/interface lattice structures, and complete server file-path manifests** for the multiscale inverse design of lithium-metal solid electrolyte interphases (SEIs).

All raw computational outputs (`5,468+` VASP DFT calculation directories across `107` main-server campaigns + dedicated GPU clusters, `1,950+` `64^3` 3D PDE solutions, and electrolyte solvation MD trajectories) are hosted in full in categorized open-access archives on **Zenodo**.

---

## Repository Directory Architecture

1. **`main_server_sei_inverse_design/` — Complete Main-Server Code Tree (`1,700+` Scripts & Drivers)**
   - Exact sanitized mirror of `<MAIN_SERVER_ROOT>/sei_inverse_design`:
     - `sei.py` & `scripts/`: High-throughput DFT input preparation (`prepare_*.py`), Slurm GPU array/recovery schedulers (`queue_*.py`), strict raw VASP `OUTCAR`/`vasprun.xml` force/stress/PAW-identity auditors (`audit_*.py`), bandgap & `6x6` finite-strain elastic tensor $C_{ij}$ extractors, vacancy/CI-NEB transport builders, and multi-objective screening routines.
     - `campaigns/<campaign_name>/`: Per-campaign `executed_driver.py`, `executed_preparer.py`, `executed_analyzer.py`, and polar/interface compensation routines across all `107` DFT & composite campaigns.
     - `models/`, `retro_synthesis_v1/`, `project_hub/`: Surrogate validation (`SevenNet` bulk/elastic benchmarks), retrosynthesis inventories, and audit reports.

2. **`p40_cluster_sei_inverse_design/` & `v100_cluster_sei_inverse_design/` — Dedicated GPU Cluster DFT/NEB, Elasticity & Screening Scripts**
   - Exact sanitized mirrors of `<P40_SERVER_ROOT>/sei_inverse_design` (`316` files) and `<V100_SERVER_ROOT>/sei_inverse_design` (`412` files), including chunked `beta-Li3N` `Wyckoff 2b -> 4f` escape drivers, strict `Li3PO4` NEB stages, held-out `PK2` finite-strain elasticity probes, metal/Li surface slab convergence auditors, and multi-objective candidate-set assemblers.

3. **`src/` & `scripts/` — Multiscale Transport, `64^3` 3D Continuum Mechanics & Inverse Network Implementation**
   - `src/periodic_kinetic_network.py`: Exact periodic non-Bravais Master-Equation `3x3` vacancy diffusivity tensor $\mathbf{D}_V$, Hermite Normal Form (`HNF`) percolation-rank proof, and correlation-factor solver.
   - `scripts/gpu_3d_composite_multiphysics.py`: Full-field `64^3` (`983,040`-DOF) FP64 CUDA/NumPy 3D FVM ionic/electronic conduction solver coupled with periodic trilinear brick FEM elasticity, polycrystalline grain tensor rotation $\mathbf{C}(\mathbf{x}) = \mathbf{R}(\mathbf{g})\cdot\mathbf{C}^{\text{DFT}}$, and heterophase peel/shear debonding traction evaluation.
   - `scripts/run_v100_3gpu_composite_atlas.py` & `run_v100_wave2..4_*.py`: Multi-GPU candidate generation, Bayesian/Sobol variance decomposition (`n = 1,000`), `[001]` vs untextured `LiF` peel stress, metallic `Ag^0` `10 vol%` percolation cliff, and Voronoi/tilt/thickness tolerance drivers.
   - `scripts/blinn_phong_3d_engine.py` & `render_*.py`: Z-buffered 3D crystal lattice, MD solvation shell, and publication figure renderers.
   - `scripts/upload_categorized_sei_to_zenodo.py`: Streaming Zenodo REST Bucket API release orchestrator for all categorized raw computational archives.

4. **`retrosynthesis/` — Stoichiometric LP/MILP Retrosynthesis & Trace-Moisture Survival**
   - `route_milp.py`, `retro_lp.py`, `route_inventory.py`, and `analyze_gassing_water_and_channel_survival.py`: Reaction-hypergraph mass/volume conservation and `<= 10 ppm H2O` trace-moisture/`HF` crown-plugging & gassing models.

5. **`structures/` & `data/` — Lattice Structures, Sanitized SQLite DB & Interactive 3D Viewers**
   - All `171` standardized ordered `.cif` crystal lattices (`192` raw catalog `.cif`s across `36` target formulas), coherent interface supercells, equilibrated `LiFSI/DME` & `LiPF6/EC-DMC` MD snapshots, `sei_crystal_phases.sqlite`, `12` V100 `64^3` JSON atlases, and standalone `.html` 3D WebGL viewers.

6. **`server_file_manifests/` — Complete Multi-Cluster File-Path Inventories (`150,000+` Project Paths)**
   - `MAIN_SERVER_DIRECTORY_SUMMARY_107_CAMPAIGNS.json` & `MAIN_SERVER_ALL_132763_FILE_PATHS.tsv`
   - `P40_CLUSTER_PROJECT_FILE_PATHS.tsv` & `V100_CLUSTER_PROJECT_FILE_PATHS.tsv`
   - Complete inventories mapping every calculation directory, script, and raw output file across all three compute clusters to the categorized Zenodo raw-data archives.

7. **`tests/` — Automated Verification Suite**
   - `167` unit and regression tests covering DFT provenance contracts, Master-Equation detailed balance, 3D FVM/FEM parity, and MILP stoichiometry.

---

## Companion Categorized Zenodo Raw Data Release

All raw DFT (`INCAR`, `KPOINTS`, `POSCAR`, `CONTCAR`, `OUTCAR`, `vasprun.xml`, `OSZICAR`, `XDATCAR`, `DOSCAR`, `EIGENVAL`), 3D continuum multiphysics, inverse candidate, and electrolyte MD datasets are organized into categorized archives on **Zenodo** (with proprietary VASP `POTCAR` bodies omitted per VASP Software GmbH license and documented via `SHA-256` + `TITEL`/`VRHFIN`/`ENMAX`/`ZVAL` headers in `00_POTCAR_FULL_PROVENANCE_5775_DIRS.json`):

| Archive | Category & Contents |
| :--- | :--- |
| `00_POTCAR_FULL_PROVENANCE_5775_DIRS.json` | Exact PAW pseudopotential `TITEL`, `VRHFIN`, `ENMAX`, `ZVAL`, and `SHA-256` checksums across `5,775+` VASP directories |
| `00_SEI_ZENODO_CATEGORY_DIRECTORY_INDEX.json` | Machine-readable mapping of all `107` main-server campaigns and cluster directories to archive categories |
| `00_SHA256SUMS_ALL_CATEGORIES.txt` | `SHA-256` integrity checksums and byte sizes for every archive |
| `01_SEI_Curated_SQLite_64Cube_Voxel_and_Inverse_Dataset.zip` | Curated SQLite crystal DB, `171` CIFs, `1,950+` `64^3` 3D FVM+FEM atlases, inverse network outputs, and interactive 3D HTML viewers |
| `02_SEI_SinglePhase_Parent_Bandgap_and_Polymorph_DFT_Raw.tar.gz` | Unfiltered raw VASP relaxation, formation energy, polymorph competition, and electronic bandgap outputs |
| `03_SEI_Elastic_Tensors_and_Shear_Stability_DFT_Raw.tar.gz` | Unfiltered raw VASP finite-strain `6x6` elastic tensor $C_{ij}$, shear stability, and buckling campaigns |
| `04_SEI_Vacancy_Diffusion_NEB_and_Periodic_Transport_DFT_Raw.tar.gz` | Unfiltered raw VASP charged/neutral vacancy formation, CI-NEB migration pathways, and periodic transport campaigns |
| `05_SEI_Interfaces_Cleavage_and_Li_Contact_DFT_Raw.tar.gz` | Unfiltered raw VASP coherent heterophase interfaces (`LiF/Li2S`, `Ag/LiF`, `Li/SEI`), cleavage, and work-of-adhesion slabs |
| `06_SEI_Composite_Texture_and_Cluster_Workflow_Raw.tar.gz` | Composite texture, backend parity, campaign logs, surrogate checkpoints, and retrosynthesis raw tables |
| `07_SEI_Electrolyte_Solvation_and_Interface_MD_Raw.tar.gz` | Unfiltered electrolyte solvation MD (`LiFSI/DME`, `LiPF6/EC-DMC`, polysulfide/nitrate) trajectories and radial solvation shells |
| `08_SEI_P40_Cluster_DFT_Raw.tar.gz` | Unfiltered raw VASP outputs (`154` runs: `beta-Li3N` escape, `Li3PO4` strict NEB, `Li/Ag` surface slabs) from the P40 GPU cluster |
| `09_SEI_V100_Cluster_DFT_Raw.tar.gz` | Unfiltered raw VASP outputs (held-out `PK2` elastic probes, campaign queues, and results) from the V100 GPU cluster |

