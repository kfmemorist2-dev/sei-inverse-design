# Wave 5 Report: Reaction-Directed Inverse Design of Solid Electrolyte Interphases (V3)

**Theme**: *Reaction-induced phase rearrangement and coupled inverse design of ion–electron transport networks*  
**Status (`2026-12-03`)**:
- **Original SQLite DB (`sei_crystal_phases.sqlite`)**: Independently verified at the row-and-polymorph level (`6 + 2 + 28 = 36` unique `target_formula` entries, zero duplicates; $\alpha/\beta$-`Li3N` split, $\beta/\gamma$-`Li3PO4` split, `AgF` fixed-affine shear diagnostic, and `Li2SO3` `0`-CIF gap documented).
- **Main Server (`battery-server`)**: Read-only progress synced (`latest.md`: `1,837` formulas, `5,756` polymorph records, `4,636` SevenNet bulk records, audited `P40` `Ag2S` elastic tensor `E = 24.40/24.31 GPa, B/G = 2.82/2.92`). **Zero jobs submitted to `main_server`**; non-P40-PAW / HSE06 / >100-atom DFT jobs queued cleanly in `main_server_deferred_dft_queue_v5.json`.
- **V100 Cluster (`veeke002`, `V100-0/1/2`)**: Completed `34 / 34` Wave 5 polymorph, antifluorite solid-solution site-occupancy/vacancy ordering, and alloy/redox endpoint calculations (`116`-structure unified `SevenNet-0_foundation` pool) + continuous Li-open grand-potential convex hulls $\Phi(\mu_{\mathrm{Li}})$ across `0.0 -> 4.0 V` vs $\mathrm{Li/Li^+}$ (`62` detailed reports, `15` reaction enthalpies — strictly tagged `mlip_sevennet0_prescreened_pending_dft_crossval`).
- **P40 Cluster (`aiserver`, `P40-0/1`)**: Active OpenACC GPU-VASP jobs `598, 603` running, `604..608` queued (`604` covers `LiSO3F` & `Pm-3m` `Li9S3N`), and new Wave 5 **Slurm Job `609` (`wave5_p40`)** queued behind `608` for PAW-PBE (`ENCUT = 650 eV`) verification of `Li2SO3`, `α-Li3N` (`mp-2251`), `β-Li3N` (`mp-2341`), and `Li9S3N_AF_cfg2_octRemote`.

---

## 1. Resolution of All 8 Re-Audit Scientific Corrections
1. **`Li3OCl` / `Li3OBr` metastability**: Confirmed **`Class_2_Kinetically_Metastable`** ($\Delta \Phi_{0\mathrm{V}} = -0.018\text{ eV/at}$ toward `Li2O + LiCl` and $-0.013\text{ eV/at}$ toward `Li2O + LiBr`).
2. **Hydroxyhalides (`Li2OHF`, `Li2OHCl`) competing reduction**: Confirmed **`Class_3`** (`R06`: `Li2OHF + 2Li -> Li2O + LiF + LiH`, $\Delta E = -1.726\text{ eV}$; `R07`: `Li2OHCl + 2Li -> Li2O + LiCl + LiH`, $\Delta E = -1.468\text{ eV}$, $V_{\mathrm{red}} = 0.75\text{ V}$).
3. **`Li3YCl6` metallic `Y⁰` formation**: Confirmed **`Class_3`** (`R08`: `Li3YCl6 + 3Li -> 6LiCl + Y⁰`, $\Delta E = -4.228\text{ eV}$, `13.7 vol%` `Y⁰`, matching 2025 *ACS Appl. Mater. Interfaces*).
4. **`Li4SnS4` reductive alloying**: Confirmed **`Class_3`** ($V_{\mathrm{red}} = 1.55\text{ V}$, decomposing via `Li7Sn2` to `4 Li2S + 0.2 Li22Sn5` with `34.0 vol%` Li–Sn alloy).
5. **Precursor stoichiometry (`R15`, `R16`)**: Programmatic conservation audit enforces **`14 / 16` Pass, `2 / 16` Fail** (rejecting unbalanced `SnF2 + Li2S -> LiF + Li4SnS4` and naive `LiHMDS -> Li3N`).
6. **Pugh $B/G$ safeguard**: Stored strictly as an empirical shearability indicator alongside $E_{\mathrm{VRH}}$, $G_{\mathrm{VRH}}$, and $A^U$; never equated to fracture toughness $K_{\mathrm{Ic}}$.
7. **Morphology-dependent electronic percolation (`wave5_reaction_phasefield_3d.py`)**: Abolishes static `10 vol%` short-circuit rule:
   - Columnar grain-boundary `Y⁰` reduction (`24.0 vol%` metal): **$z$-spanning short** ($\sigma_{e^-, z} = 24.0\text{ S/cm}$).
   - Anode-floor-confined passivation (`15.8 vol%` metal `> 10%`): **non-spanning insulating** ($\sigma_{e^-, z} = 1.38 \times 10^{-13}\text{ S/cm}$).
   - `R01` solid-solution rearrangement (`Li3N + 2LiCl -> Li5NCl2`): **`0.0 vol%` metal**, $\sigma_{e^-, z} = 1.00 \times 10^{-13}\text{ S/cm}$.
8. **Strict provenance separation**: All `SevenNet-0` energies/barriers carry `mlip_sevennet0_prescreened_pending_dft_crossval`; DFT cross-validation is tracked separately via `P40` VASP (`604..609`) and `main_server_deferred_dft_queue_v5.json`.

---

## 2. Key Wave 5 Discoveries Across the Five Priority Families (`SevenNet-0` Pre-Screen, Pending DFT Cross-Validation)

| Family | Champion Phase / Ordering | Admission Class | $E_{\mathrm{VRH}}$ (GPa) | Pugh $B/G$ | $E_m$ (eV) | $[V_{\mathrm{red}}, V_{\mathrm{ox}}]$ (V) | $\Delta \Phi_{0\mathrm{V}}$ (eV/at) | Key Finding |
| --- | --- | --- | ---: | ---: | ---: | :---: | ---: | --- |
| **P1 Thionitride** | **`Li9S3N`** (`Pm-3m` & `octRemote`) | **Class 1** | **86.3** | 1.07 | **0.093** | `[0.0, 4.0]` | **0.000** | Exothermic `R12: 3Li2S + Li3N -> Li9S3N` (`-0.184 eV`), `0%` metal, ultra-fast `0.093 eV` interstitialcy transport (P40 VASP Jobs `604, 609` queued) |
| **P0 Nitridohalide** | **`Li5NCl2`** (`mp-29151` vs `mp-37498` / `AF`) | **Class 1 / Class 2** | 69.9 / 65.8 | 1.38 / 1.03 | **0.326 -> 0.151** | `[0.0, 4.0]` | **0.000** | `R01: Li3N + 2LiCl -> Li5NCl2` (`-0.014 eV`); polymorph/vacancy disorder cuts $E_m$ by >2× (explaining *JMCA* 2025 conductivity spread!) |
| **P0 Nitridohalide** | **`Li9N2Cl3`** (`AF_cfg1..cfg3`) | **Class 2** (entropic) | 57.9–61.2 | 1.00–1.15 | **0.100** (`cfg3`) | Metastable (`+29 meV/at`) | -0.031 | Confirms entropy-stabilized disordered antifluorite solid solution; vacancy-N local ordering tunes $E_m$ down to `0.10 eV` |
| **P1 Bromide** | **`Li5NBr2`** / **`Li10N3Br`** / **`Li6NBr3`** | **Class 1** | 47.6 / 66.2 / 44.8 | 1.13 / 1.40 / 1.13 | **0.098 / 0.177 / 0.185** | `[0.0, 4.0]` | **0.000** | All three Br nitridohalides are `0 V`-stable (`R03 = -0.075 eV`) with fast `0.10–0.19 eV` barriers |
| **P0 Ternary Nitride** | **`Li3AlN2`** / **`Li5SiN3`** (`Ia-3`) | **Class 1** | **204.7 / 159.0** | 1.13 / 1.05 | **0.159 / 0.278** | `[0.0, 4.0]` | **0.000** | Ultra-stiff `0 V`-immune protective scaffolds with fast intrinsic 3D `Li+` transport |
| **P0 Ternary Nitride** | **`LiMgN`** / **`LiCaN`** / **`Li3BN2`** | **Class 1** | 182.0 / 100.8 / 111.0 | 1.21 / **1.71** / 1.60 | 1.79 / 1.70 / 0.53 | `[0.0, 4.0]` | **0.000** | Exothermic `R10` (`-0.432 eV`) & `R10_Ca` (`-1.478 eV`); high bulk $E_m$ means they function as electronic-blocking / structural scaffolds |
| **P1 Chalcogenide** | **`Li4SSe`** (`Li2S_{0.5}Se_{0.5}`) | **Class 1** (entropic) | 62.3 | 1.31 | **0.193** | `[0.0, 4.0]` | -0.007 | Mixed-anion solid-solution softening cuts $E_m$ from `0.33 eV` (`Li2S`) to `0.193 eV` |
| **P1 Fluoride** | **`SrF2`** (vs `LaF3, CaF2, CsF`) | **Class 1** | **87.3** | **1.88** | — | `[0.0, 4.0]` | **0.000** | Only `0 V`-immune alkaline-earth/rare-earth fluoride (`LaF3` $V_{\mathrm{red}}=0.55\text{ V}$, `CsF` $0.60\text{ V}$, `CaF2` $0.15\text{ V}$) |
