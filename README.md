# Multiscale Inverse Design of Lithium-Metal Solid Electrolyte Interphases (SEI)

[![Zenodo Raw Dataset](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24719156-blue)](https://doi.org/10.5281/zenodo.24719156)
[![License: MIT (Code)](https://img.shields.io/badge/Code_License-MIT-green.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Data_License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **Guide for Peer Reviewers (Referees)**  
> This repository and its companion open-access **Zenodo Raw Data Repository ([`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156))** provide the complete, unfiltered computational record and full source-code reproducibility suite for our study on the **rational definition, 3D electro-chemo-mechanical modeling, inverse microstructural generation, and stoichiometric retrosynthesis of lithium-metal solid electrolyte interphases (SEIs)**.  
> - **All Source Codes, Solvers, Lattice Structures & Path Manifests** are hosted in this GitHub repository (`https://github.com/kfmemorist2-dev/sei-inverse-design`).  
> - **All Unfiltered Raw DFT, 3D Continuum & Electrolyte MD Outputs (`4.38 GB` compressed across `10` categorized archives)** are hosted on Zenodo ([`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)).

---

## 1. Scientific Scope & Core Motivation

Engineering a mechanically resilient, ionically fast, and electronically insulating solid electrolyte interphase (SEI) on lithium metal remains a grand challenge because single-component inorganic phases exhibit fundamental property trade-offs:
- Halides such as $\text{LiF}$ provide wide electronic bandgaps ($E_g > 8\text{ eV}$) and high bulk stiffness, yet suffer from ultra-high bulk $\text{Li}^+$ migration barriers and severe normal **peel debonding tractions** ($\sigma_{nn}^+$) at brittle heterophase boundaries during uneven Li plating/stripping.
- Fast $\text{Li}^+$ conductors ($\text{Li}_2\text{S}$, $\text{Li}_3\text{N}$, $\text{Li}_2\text{O}$, argyrodites, anti-perovskites) lower ionic resistance, yet undergo anisotropic shear/buckling instabilities, narrower reductive/electronic windows, or severe chemical degradation under trace moisture ($\text{H}_2\text{O}/\text{HF}$).
- Conventional trial-and-error electrolyte formulation lacks a quantitative bridge connecting **atomic-scale crystal/defect physics** $\rightarrow$ **3D polycrystalline composite mechanics & percolation** $\rightarrow$ **inverse microstructural design** $\rightarrow$ **stoichiometrically closed wet-lab synthesis**.

### Objectives of This Work
1. **Construct a Standardized *Ab Initio* SEI Crystal, Defect, Elastic & Interface Library**: Compute and audit `171` standardized ordered inorganic crystal structures (`192` catalog polymorphs across `36` SEI chemistries) via `5,468+` raw VASP DFT calculations spanning thermodynamic hulls, electronic bandgaps ($E_g$), finite-strain $6 \times 6$ elastic stiffness tensors ($C_{ij}$), charged/neutral $\text{Li}^+$ vacancy kinetics, CI-NEB barriers, and coherent heterophase interfaces ($\text{LiF}/\text{Li}_2\text{S}$, $\text{Ag}/\text{LiF}$, $\text{Li}/\text{SEI}$), complemented by explicit electrolyte solvation MD trajectories.
2. **Establish Exact Periodic Non-Bravais Transport**: Formulate a rigorous periodic Master-Equation solver yielding the exact $3 \times 3$ vacancy diffusivity tensor $\mathbf{D}_V$ and Hermite Normal Form (`HNF`) 3D topological percolation proofs without heuristic path assumptions.
3. **Resolve 3D Polycrystalline Composite Mechanics & Transport (`64^3` Full-Field PDEs)**: Couple 3D finite-volume (FVM) ionic/electronic conduction with periodic trilinear brick finite-element (FEM) elasticity (`983,040` DOFs per realization) incorporating grain-wise crystal orientation tensor rotation $\mathbf{C}(\mathbf{x}) = \mathbf{R}(\mathbf{g}) \cdot \mathbf{C}^{\text{DFT}}$ to quantify interfacial peel/shear debonding tractions across `1,950+` 3D composite microstructures.
4. **Formulate Quantitative Desirable-SEI Criteria & Inverse Generation Network**: Define the target composite SEI design space (`XSEI` / `SEI-1`) and train a physics-constrained inverse inference/generation architecture mapping target electro-chemo-mechanical descriptors directly back to 3D phase fractions, spatial layering, crystallographic texture (`[001]` $\text{LiF}$), and metallic percolation thresholds (`< 10 vol%` $\text{Ag}^0$).
5. **Derive Stoichiometrically Closed Retrosynthesis Routes**: Solve reaction-hypergraph mixed-integer linear programming (MILP) synthesis pathways with explicit gas-evolution bounds and $\le 10\text{ ppm }\text{H}_2\text{O}$ trace-moisture channel-survival verification to guide wet-lab synthesis against conventional SEI controls.

---

## 2. Closed-Loop Workflow Overview

```mermaid
flowchart LR
    A["Stage I: Ab Initio & MD Library\n171 Crystals (36 Formulas)\n5,468+ VASP DFT Runs + MD"] --> B["Stage II: Periodic Transport\nNon-Bravais Master Equation\n3x3 D_V Tensor & HNF Rank"]
    B --> C["Stage III: 64^3 3D Multiphysics\nCoupled FVM + Brick FEM\n1,950+ Polycrystalline Twins"]
    C --> D["Stage IV: Desirable SEI & Inverse Net\nTarget XSEI / SEI-1 Criteria\nInverse Microstructure Inference"]
    D --> E["Stage V: MILP Retrosynthesis\nReaction Hypergraph & <=10 ppm H2O\nWet-Lab Protocol & Controls"]
```

### Summary of Key Datasets & Quantitative Scope

| Module / Scale | Scope & Volume | Key Computed Quantities | Code Location (GitHub) | Raw Data Archive (Zenodo) |
| :--- | :--- | :--- | :--- | :--- |
| **Crystal & Polymorph Catalog** | `171` standardized ordered CIFs (`192` raw polymorphs, `36` formulas) | Space groups, Wyckoff sublattices, convex-hull $\Delta E_{\text{hull}}$, bandgaps $E_g$ | [`structures/`](structures/), [`data/sei_crystal_phases.sqlite`](data/) | `01_...Dataset.zip`, `02_...Polymorph_DFT_Raw.tar.gz` |
| **Elasticity & Shear Stability** | Full finite-strain $6 \times 6$ $C_{ij}$ campaigns + GPU PK2 parity | $C_{ij}$, bulk/shear/Young's moduli ($K, G, E$), universal anisotropy $A^U$, $\alpha/\beta\text{-Li}_3\text{N}$ buckling | [`main_server_sei_inverse_design/`](main_server_sei_inverse_design/), [`v100_cluster_sei_inverse_design/`](v100_cluster_sei_inverse_design/) | `03_...Elastic_Tensors...tar.gz`, `09_...V100...tar.gz` |
| **Vacancy, CI-NEB & Periodic $\mathbf{D}_V$** | Charged/neutral vacancies, CI-NEB saddles, `3x3x3` size controls | $E_f(V_{\text{Li}})$, migration barriers $E_m$, exact $3 \times 3$ $\mathbf{D}_V$, `HNF` percolation rank | [`src/periodic_kinetic_network.py`](src/periodic_kinetic_network.py), [`p40_cluster_sei_inverse_design/`](p40_cluster_sei_inverse_design/) | `04_...Vacancy_Diffusion_NEB...tar.gz`, `08_...P40...tar.xz` |
| **Heterophase Interfaces & Adhesion** | Coherent interface supercells & cleavage slabs | Interfacial energy $\gamma_{\text{int}}$, work of adhesion $W_{\text{ad}}$, Li contact stability | [`structures/`](structures/), [`main_server_sei_inverse_design/campaigns/`](main_server_sei_inverse_design/) | `05_...Interfaces_Cleavage...tar.gz` |
| **`64^3` 3D Continuum Multiphysics** | `1,950+` full-field 3D composite PDEs (`983,040` DOFs each) | $\sigma_{\text{ion}}^{\text{eff}}$, $\sigma_e^{\text{eff}}$, `99th`-pct peel traction $\sigma_{nn}^+$, `[001]` texture gain, Sobol ($n=1,000$) | [`scripts/gpu_3d_composite_multiphysics.py`](scripts/gpu_3d_composite_multiphysics.py), [`scripts/run_v100_*.py`](scripts/) | `01_...Dataset.zip`, `06_...Composite_Texture...tar.gz` |
| **Inverse Network & MILP Synthesis** | Conditional inverse generator + stoichiometric hypergraph MILP | Target `XSEI` (`SEI-1`) synthesis, `< 10 vol%` $\text{Ag}^0$ bound, $\le 10\text{ ppm }\text{H}_2\text{O}$ survival | [`retrosynthesis/`](retrosynthesis/), [`main_server_sei_inverse_design/retro_synthesis_v1/`](main_server_sei_inverse_design/) | `01_...Dataset.zip`, `06_...Composite_Texture...tar.gz` |
| **Electrolyte Solvation MD** | Explicit `LiFSI/DME`, `LiPF6/EC-DMC`, LiPS/$\text{NO}_3^-$ boxes | Equilibrated trajectories, radial solvation shells, anion-derived precursor clusters | [`structures/`](structures/), [`scripts/`](scripts/) | `07_...Electrolyte_Solvation...MD_Raw.tar.gz` |

---

## 3. Repository Structure (Referee Navigation Guide)

Every directory is organized by scientific function so reviewers can inspect individual methods or run end-to-end verification without hunting through flat scripts:

```text
sei-inverse-design/
├── README.md                                 # Master overview, scope, Zenodo mapping & 5-minute referee guide
├── LICENSE                                   # MIT License (source code)
├── requirements.txt                          # Pinned Python scientific stack (NumPy, SciPy, Pymatgen, ASE, Pytest)
│
├── src/                                      # Core analytical physics modules
│   └── periodic_kinetic_network.py           # Exact non-Bravais periodic Master-Equation 3x3 D_V & HNF percolation solver
│
├── scripts/                                  # 3D Continuum PDE solvers, inverse screening, Zenodo uploader & 3D renderers
│   ├── gpu_3d_composite_multiphysics.py      # Full-field 64^3 FP64 FVM conduction + periodic brick FEM elasticity solver
│   ├── run_v100_3gpu_composite_atlas.py      # Multi-GPU 3D composite microstructure atlas generator
│   ├── run_v100_wave2_*.py .. wave4_*.py     # Texture peel mechanics, Ag^0 percolation cliff, Sobol (n=1,000) & tolerances
│   ├── blinn_phong_3d_engine.py              # Z-buffered 3D lattice, MD solvation shell & composite voxel renderer
│   └── upload_categorized_sei_to_zenodo.py   # Streaming Zenodo REST Bucket API release orchestrator
│
├── retrosynthesis/                           # Stoichiometric LP/MILP retrosynthesis & trace-moisture channel survival
│   ├── route_milp.py & retro_lp.py           # Reaction-hypergraph MILP/LP precursor-to-target SEI stoichiometry solvers
│   ├── route_inventory.py                    # Precursor thermodynamic & molar-volume inventory
│   └── analyze_gassing_water_and_channel_survival.py  # <= 10 ppm H2O / HF crown-plugging & gas-evolution bounds
│
├── structures/                               # All 171 standardized CIF crystal lattices, interfaces & MD solvation snapshots
├── data/                                     # Sanitized SQLite crystal DB, 64^3 V100 JSON atlases & 3D WebGL HTML viewers
├── tests/                                    # 167 automated unit & regression tests (DFT contracts, Master-Eq, FVM/FEM, MILP)
│
├── main_server_sei_inverse_design/           # Complete sanitized mirror of main HPC cluster (2,289 scripts across 107 campaigns)
│   ├── sei.py & scripts/                     # High-throughput VASP input builders, Slurm GPU schedulers & raw OUTCAR auditors
│   ├── campaigns/<107_campaign_folders>/     # Exact executed_driver.py, executed_preparer.py & executed_analyzer.py per campaign
│   ├── models/                               # SevenNet MLIP bulk/elastic parity & surrogate benchmarks
│   └── retro_synthesis_v1/                   # Server-side retrosynthesis screening drivers
│
├── p40_cluster_sei_inverse_design/           # Dedicated P40 GPU cluster scripts (beta-Li3N escape, Li3PO4 NEB, Li/Ag slabs)
├── v100_cluster_sei_inverse_design/          # Dedicated V100 GPU cluster scripts (PK2 elasticity parity, cutoff/k-mesh checks)
│
└── server_file_manifests/                    # Complete 153,758-file multi-cluster path manifests & SHA-256 checksums
    ├── 00_SEI_ZENODO_CATEGORY_DIRECTORY_INDEX.json
    ├── 00_SHA256SUMS_ALL_CATEGORIES.txt
    ├── MAIN_SERVER_DIRECTORY_SUMMARY_107_CAMPAIGNS.json
    ├── MAIN_SERVER_ALL_132763_FILE_PATHS.tsv
    ├── P40_CLUSTER_PROJECT_FILE_PATHS.tsv
    └── V100_CLUSTER_PROJECT_FILE_PATHS.tsv
```

---

## 4. Companion Categorized Zenodo Raw Data Release (`10.5281/zenodo.24719156`)

All raw computational outputs (`INCAR`, `KPOINTS`, `POSCAR`, `CONTCAR`, `OUTCAR`, `vasprun.xml`, `OSZICAR`, `XDATCAR`, `DOSCAR`, `EIGENVAL`, MD trajectories, and $64^3$ PDE solutions) are neatly organized into numbered, self-contained category archives on Zenodo ([`https://doi.org/10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)):

| Zenodo File | Size | SHA-256 Prefix | Scientific Category & Unfiltered Contents |
| :--- | :---: | :---: | :--- |
| `00_README_FOR_PEER_REVIEWERS.md` | `14 KB` | *(text)* | Top-level referee guide to dataset scope, archive layout, and verification steps |
| `00_SEI_ZENODO_CATEGORY_DIRECTORY_INDEX.json` | `5.9 KB` | `35ead568...` | Machine-readable mapping of all `107` main-server campaigns to archive categories |
| `00_POTCAR_FULL_PROVENANCE_5775_DIRS.json` | `3.69 MB` | `4c1014be...` | Exact PAW `TITEL`, `VRHFIN`, `ENMAX`, `ZVAL` & `SHA-256` across `5,775` VASP dirs |
| `00_SHA256SUMS_ALL_CATEGORIES.txt` | `1.5 KB` | *(text)* | Full `SHA-256` checksums and byte sizes for all categorized archives |
| `01_SEI_Curated_SQLite_64Cube_Voxel_and_Inverse_Dataset.zip` | `25.57 MB` | `ac194f05...` | **Quick-Inspect Package**: SQLite DB, `171` CIFs, `1,950+` $64^3$ atlases, inverse outputs & 3D HTML viewers |
| `02_SEI_SinglePhase_Parent_Bandgap_and_Polymorph_DFT_Raw.tar.gz` | `1,063.18 MB` | `4a843cd3...` | Unfiltered raw VASP bulk relaxations, convex-hull energies & bandgaps (`40` campaign dirs) |
| `03_SEI_Elastic_Tensors_and_Shear_Stability_DFT_Raw.tar.gz` | `235.19 MB` | `19befe2c...` | Unfiltered raw VASP finite-strain $6 \times 6$ $C_{ij}$, shear & buckling runs (`21` campaign dirs) |
| `04_SEI_Vacancy_Diffusion_NEB_and_Periodic_Transport_DFT_Raw.tar.gz` | `265.49 MB` | `65c40611...` | Unfiltered raw VASP charged/neutral vacancies, CI-NEB & supercell size controls (`25` campaign dirs) |
| `05_SEI_Interfaces_Cleavage_and_Li_Contact_DFT_Raw.tar.gz` | `5.05 MB` | `43363a60...` | Unfiltered raw VASP heterophase interfaces, cleavage & Li adhesion slabs (`9` campaign dirs) |
| `06_SEI_Composite_Texture_and_Cluster_Workflow_Raw.tar.gz` | `377.84 MB` | `561d9699...` | Composite texture campaigns, MLIP surrogate parity logs & retrosynthesis tables (`23` dirs) |
| `07_SEI_Electrolyte_Solvation_and_Interface_MD_Raw.tar.gz` | `2,224.68 MB` | `aad5b2bd...` | Unfiltered electrolyte solvation MD trajectories & solvation clusters (`LiFSI/DME`, `LiPF6/EC-DMC`, LiPS) |
| `08_SEI_P40_Cluster_DFT_Raw.tar.xz` | `33.32 MB` | `7ef1d223...` | Unfiltered raw VASP runs (`154` dirs: $\beta\text{-Li}_3\text{N}$ escape, $\text{Li}_3\text{PO}_4$ NEB, Li/Ag slabs) from P40 cluster |
| `09_SEI_V100_Cluster_DFT_Raw.tar.gz` | `147.21 MB` | `6a75c902...` | Unfiltered raw VASP runs (held-out `PK2` elastic probes & convergence checks) from V100 cluster |

---

## 5. Five-Minute Verification Quick-Start for Referees

Reviewers can verify the mathematical solvers, crystal database, retrosynthesis proofs, and 3D continuum results on any standard laptop (Python `>= 3.10`, no GPU required for verification):

### Step 1 — Clone & Install Lightweight Scientific Dependencies
```bash
git clone https://github.com/kfmemorist2-dev/sei-inverse-design.git
cd sei-inverse-design
pip install -r requirements.txt
```

### Step 2 — Run the Automated Verification Suite (`167` Tests)
```bash
pytest tests/ -q
```
This validates detailed balance and Hermite Normal Form (`HNF`) percolation rank in the periodic non-Bravais Master-Equation solver, 3D FVM conduction and brick FEM Voigt/Reuss bounds, DFT raw-output provenance parsers, and stoichiometric MILP mass/volume conservation.

### Step 3 — Query the Standardized `171`-Crystal SQLite Database
```bash
python -c "import sqlite3; con=sqlite3.connect('data/sei_crystal_phases.sqlite'); print('Tables:', [r[0] for r in con.execute(\"SELECT name FROM sqlite_master WHERE type='table'\")]); print('Sample phases:', con.execute('SELECT formula, spacegroup_symbol, spacegroup_number FROM crystal_phases LIMIT 8').fetchall())"
```

### Step 4 — Inspect Interactive 3D Crystal & Composite Microstructure Viewers
Open any standalone `.html` file inside [`data/`](data/) directly in Chrome/Edge/Firefox/Safari (zero server setup required) to interactively rotate, slice, and inspect the 3D crystal lattices, $64^3$ composite microstructures, and peel-stress fields.

### Step 5 — Verify Stoichiometric MILP Retrosynthesis & Trace-Moisture Survival
```bash
python retrosynthesis/analyze_gassing_water_and_channel_survival.py
```

### Step 6 — Explore the Expanded V4 `68`-Formula SEI Crystal & Phase-Rearrangement Discovery Atlas
See [`discovery_68formulas_v4/`](discovery_68formulas_v4/) and [`STAGE_A_68FORMULA_DISCOVERY_REPORT_V4.md`](discovery_68formulas_v4/STAGE_A_68FORMULA_DISCOVERY_REPORT_V4.md) for the complete `68`-formula ordered SEI crystal screening (`80` CIFs + supplementary `0`-valent elemental references, `$6\times 6$ $C_{ij}$` Pugh $B/G$ ductility, `HNF` 3D hopping rank, `CI-NEB` saddle barriers, `HiGHS` LP `0 V` `Li⁰`-contact grand-canonical phase equilibria, `G4` conductive-metal percolation gate, `42` molecular precursors, and `19` explicit phase-rearrangement reaction energetics):
```bash
python -c "import json; d=json.load(open('discovery_68formulas_v4/results/stageA_68formulas_complete_atlas.json', encoding='utf-8')); print('Born-stable:', d['born_stable_count'], '| 0V-stable vs Li0:', d['thermodynamically_0V_stable_count'])"
```

### Step 7 — Explore the Wave 5 Reaction-Directed Inverse Design Database (`170` Formulas), Open Grand-Potential Diagrams & Coupled 3D Phase-Field Ion–Electron Percolation
See [`wave5_reaction_inverse_design_v3/`](wave5_reaction_inverse_design_v3/) and [`WAVE5_REACTION_INVERSE_DESIGN_REPORT_V3.md`](wave5_reaction_inverse_design_v3/WAVE5_REACTION_INVERSE_DESIGN_REPORT_V3.md) for the Wave 5 V3 expanded database (`170` deduplicated chemical formulas, `41` prioritized first-batch candidates across `Li–N–Cl`, `Li–N–Br`, `Li–M–N`, `Li–S–N`, chalcogenides, antiperovskites, and reconstructive probes, `16` stoichiometrically audited reactions with `14/16` pass, direct SQLite `6+2+28=36` polymorph audit, continuous `0.0 -> 4.0 V` Li-open grand-potential convex hulls $\Phi(\mu_{\mathrm{Li}})$, 3-Class admission taxonomy, coupled 3D reaction–diffusion phase-field dual ion–electron percolation solver, `P40` VASP Job `609` staging, and `main_server_deferred_dft_queue_v5.json`):
```bash
python wave5_reaction_inverse_design_v3/audit_wave5_database_v3.py
python wave5_reaction_inverse_design_v3/wave5_reaction_phasefield_3d.py
```

---

## 6. VASP Pseudopotential (`POTCAR`) Compliance & Reproducibility Policy

In strict accordance with the **VASP Software GmbH academic license**, proprietary PAW `POTCAR` pseudopotential bodies are excluded from public archives (along with temporary binary wavefunction scratch files `WAVECAR`, `CHG`, `CHGCAR`, `PROCAR`, `LOCPOT`). Every other raw VASP input and output file (`INCAR`, `KPOINTS`, `POSCAR`, `CONTCAR`, `OUTCAR`, `vasprun.xml`, `OSZICAR`, `XDATCAR`, `DOSCAR`, `EIGENVAL`) is preserved intact.  
To guarantee 100% bit-level *ab initio* reproducibility, `00_POTCAR_FULL_PROVENANCE_5775_DIRS.json` records the exact PAW `TITEL`, `VRHFIN`, `LEXCH`, `ENMAX`, `ZVAL`, and `SHA-256` hash of the `POTCAR` used in every single VASP calculation directory (`5,775` directories). Licensed VASP users can regenerate identical `POTCAR`s directly from their standard VASP PAW_PBE library and verify exact `SHA-256` matches prior to re-running any directory.

---

## 7. License, Data Availability & Citation

- **Source Code (`https://github.com/kfmemorist2-dev/sei-inverse-design`)**: Released under the [MIT License](LICENSE).
- **Open-Access Categorized Raw Datasets (`4.59 GB`, `13` Files)**: Permanently archived on Zenodo under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/):
  - **Version v1.0.0 DOI**: [`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156) ([`https://zenodo.org/records/24719156`](https://zenodo.org/records/24719156))
  - **Concept DOI (all versions)**: [`10.5281/zenodo.24719154`](https://doi.org/10.5281/zenodo.24719154)

```bibtex
@dataset{sei_inverse_design_dataset_2026,
  author       = {{SEI Inverse Design Consortium}},
  title        = {{Multiscale Inverse Design of Lithium-Metal Solid Electrolyte Interphases (SEI): Complete Categorized Raw VASP DFT, 64^3 3D Electro-Chemo-Mechanical Continuum, Inverse Generation, and Electrolyte Solvation MD Datasets}},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.24719156},
  url          = {https://doi.org/10.5281/zenodo.24719156}
}
```

