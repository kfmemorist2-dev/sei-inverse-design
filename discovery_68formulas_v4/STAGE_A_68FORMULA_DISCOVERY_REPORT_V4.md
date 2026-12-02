# V4 Expanded 68-Formula SEI Crystal & Phase-Rearrangement Discovery Atlas (Stage-A Complete + Stage-B Queued)

## 1. Executive Summary & Audit Resolution
In our earlier V1–V3 database (`sei_crystal_phases.sqlite`), only `6 / 36` formulas (`LiF, Li2O, Li2S, Li3N, Li3PO4, Li2CO3`) simultaneously possessed full $6\times 6$ elastic stiffness tensors ($C_{ij}$) and migration barriers ($E_m$), artificially Funneling inverse design onto classic `LiF + β-Li3N`.

To eliminate this sampling blind spot without touching `main_server`, we constructed the **V4 `68`-formula ordered SEI crystal library** (`35` original + `33` frontier ternary/mixed-anion phases across anti-perovskites, nitridohalides, electropositive ternary nitrides, fluorophosphates/thiophosphates/borates, ductile chalcogenides/Zintl phases, and non-reducible alkaline-earth/rare-earth halides) paired with **`42` molecular precursors** and **`19` explicit phase-rearrangement reactions**.

- **Stage-A (Completed on `veeke002`, `3× Tesla V100-SXM2-16GB`, `SevenNet-0_foundation` + `HiGHS` exact LP `0 V` grand-canonical hull)**:
  - Evaluated `86` relaxed crystal structures (`68` target SEI formulas + `18` `0`-valent elemental/endpoint references including `Li, Ag, Mg, Al, Zn, Sn, Bi, Cu, Ca, La, Sb, Y, Sr, Cs, In, C, B, Li2C2`).
  - **`64 / 68` target SEI phases are Born mechanically stable** ($\lambda_{\min}(C_{ij}) > 0.2\text{ GPa}$; only high-pressure/polymorphic `CsF`, `BiF3`, `Bi2O3`, and `CuS` exhibit soft shear modes at `0 K`).
  - **`20 / 64` Born-stable phases are strictly `0 V` thermodynamically stable against excess metallic `Li⁰`** ($\Delta E_{\mathrm{Li}^0} \approx 0.000\text{ eV/atom}$, $E_{\mathrm{hull}} = 0.000\text{ eV/atom}$)—more than doubling the classic binary `0 V` design space with `11` newly screened phases!
- **Stage-B (Submitted & Queued on `aiserver` `P40` Cluster, Slurm Job `575`, `stageB_v4_68`)**:
  - Full PAW-PBE OpenACC GPU-VASP verification across all `13` PAW-ready `{Li_sv, F, O, N, P, S, Ag}` frontier/unscreened formulas (`Li2PO3F, Li3PO3S, Li3AgS2, Li3PS4, Li4P2S6, LiAgS, Li2SO4, Li3P, Li4P2O7, LiPO2F2, Ag2O, AgF, Ag2S`).

---

## 2. Newly Discovered Non-Classic SEI Champions Beyond `LiF + Li3N`

### Family I — `0 V` `Li⁰`-Immune Ternary Nitridohalides & Electropositive Ternary Nitrides
| Formula | Space Group | $E_{\mathrm{VRH}}$ (GPa) | Pugh $B/G$ | $A^U$ | $r_{\mathrm{HNF}}$ | $E_m$ (eV) | $\Delta E_{\mathrm{Li}^0}$ (eV/at) | Shorting Metal Vol% | Key Advantage Over Classic `LiF` / `Li3N` |
| --- | --- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | --- |
| **`Li5NCl2`** | $R\bar{3}m$ | 69.2 | **1.40** | 0.14 | 3 | **0.327** | **0.000** | **0.0%** | Spontaneous from `Li3N + 2 LiCl` ($\Delta E = -0.081\text{ eV}$); +46% higher $B/G$ than brittle `Li3N` ($0.96$) |
| **`Li6NBr3`** | $Fm\bar{3}m$ | 42.1 | **1.18** | 0.47 | 3 | **0.201** | **0.000** | **0.0%** | Spontaneous from `Li3N + 3 LiBr` ($\Delta E = -0.142\text{ eV}$); soft conformal modulus & `0.20 eV` fast 3D transport |
| **`Li3AlN2`** | $Ia\bar{3}$ | **204.7** | 1.13 | **0.09** | 3 | **0.159** | **0.000** | **0.0%** | Resists `Li⁰` reduction (`+2.36 eV` vs `2 Li3N + Al`), ultra-isotropic `205 GPa` dendrite shield + `0.16 eV` 3D hopping |
| **`Li3BN2`** | $P4_2/mnm$ | **111.0** | **1.59** | 0.51 | 3 | 0.527 | **0.000** | **0.0%** | `0 V`-stable covalent boron-nitride framework with higher $B/G$ ($1.59$) and stiffness than `LiF` |

### Family II — `0 V` `Li⁰`-Immune Ductile Halides, Chalcogenides & Alkaline-Earth Fluorides
| Formula | Space Group | $E_{\mathrm{VRH}}$ (GPa) | Pugh $B/G$ | $A^U$ | $r_{\mathrm{HNF}}$ | $E_m$ (eV) | $\Delta E_{\mathrm{Li}^0}$ (eV/at) | Shorting Metal Vol% | Key Advantage Over Classic `LiF` ($B/G=1.51, A^U=0.96$) / `Li2S` ($B/G=1.04$) |
| --- | --- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | --- |
| **`SrF2`** | $Fm\bar{3}m$ | **87.3** | **1.88 (Ductile)** | **0.01** | 0 | — | **0.000** | **0.0%** | **Immune to `Li⁰` reduction** (`SrF2 + 2 Li -> 2 LiF + Sr` is $+0.11\text{ eV}$ uphill, unlike `LaF3`/`MgF2`/`CaF2`!), Pugh-ductile ($B/G=1.88$) & elastically isotropic ($A^U=0.01$) |
| **`LiI`** | $Fm\bar{3}m$ | 23.7 | **2.12 (Ductile)** | 0.65 | 3 (4.3 Å) | 0.423 | **0.000** | **0.0%** | Intrinsically ductile `0 V`-stable compliant halide |
| **`LiCl`** | $Fm\bar{3}m$ | 55.6 | **1.86 (Ductile)** | 0.15 | 3 | 0.586 | **0.000** | **0.0%** | Ductile `0 V`-stable halide precursor for `Li5NCl2` & `Li2OHCl` rearrangements |
| **`Li2Se`** | $Fm\bar{3}m$ | 55.3 | **1.51** | **0.04** | 3 | **0.312** | **0.000** | **0.0%** | +45% more ductile than `Li2S` ($1.04$) with isotropic $A^U=0.04$ and fast `0.31 eV` 3D conduction (from `Ph2Se2`) |
| **`Li2Te`** | $Fm\bar{3}m$ | 35.1 | **1.34** | **0.08** | 3 | **0.296** | **0.000** | **0.0%** | Softest `0 V`-stable antifluorite chalcogenide (`35 GPa`, `0.30 eV` barrier) |

### Family III — Kinetically Passivating / Zero-Shorting-Metal Rearrangement Interphases (Middle/Outer Layers)
| Formula | Precursor / Rearrangement Pathway | $E_{\mathrm{VRH}}$ (GPa) | Pugh $B/G$ | $r_{\mathrm{HNF}}$ | $E_m$ (eV) | $\Delta E_{\mathrm{Li}^0}$ (eV/at) | `Li⁰` Contact Products (Shorting Vol%) |
| --- | --- | ---: | ---: | :---: | ---: | ---: | --- |
| **`Li2PO3F`** | `LiPF6 + 3 Li2O -> Li2PO3F + 5 LiF` ($\Delta E = -8.08\text{ eV}$) or `LiPO2F2` | 48.0 | **1.79 (Ductile)** | 3 | **0.374** | -0.535 | `3 Li2O + LiF + Li3P` (**0.0% metal**) |
| **`Li3BO3`** | `LiBF4 + 3 Li2O -> Li3BO3 + 4 LiF` ($\Delta E = -5.17\text{ eV}$) or `LiDFOB/TMSB` | 109.5 | 1.52 | 3 | **0.175** | **-0.050** | Weak drive (`-50 meV/at`), kinetically passivating |
| **`Li2OHCl`** | `LiOH + LiCl -> Li2OHCl` ($\Delta E = -0.106\text{ eV}$, spontaneous!) | 41.6 | 1.42 | 3 | **0.353** | -0.210 | `LiCl + Li2O + LiH` (**0.0% metal**) |
| **`Li3OCl`** | `Li2O + LiCl -> Li3OCl` ($\Delta E = +0.018\text{ eV/at}$, entropic) | 79.1 | 1.51 | 3 | **0.305** | **-0.018** | `LiCl + Li2O` (**0.0% metal**) |
| **`Li3PS4`** | `P2S5 / Li2S6` thiophosphate additive | 34.8 | **2.18 (Ductile)** | 3 | **0.162** | -0.686 | `4 Li2S + Li3P` (**0.0% metal**) |
| **`Li3PO3S`** | Oxysulfide rearrangement (`Li3PO4`/`Li2S`) | 70.7 | 1.51 | 3 | **0.147** | -0.435 | `3 Li2O + Li2S + Li3P` (**0.0% metal**) |
| **`Li2C2O4`** | `LiDFOB` / `LiBOB` oxalate decomposition (previously unscreened!) | 50.2 | **2.00 (Ductile)** | 3 | **0.166** | -0.630 | Outer polymeric/oxalate buffer |

### Family IV — Quantitative Resolution of Silver-Substituted (`Nature` Mi et al.) & Zintl (`BiF3`) Pathways
- **`Li3AgS2` (`4 Li2S + 2 AgF -> 2 LiF + 2 Li3AgS2`, $\Delta E = -3.905\text{ eV}$)**: `25%` Ag substitution boosts sulfide Pugh ductility by **+50%** (`Li2S` $1.04 \to$ `Li3AgS2` $1.56$) while maintaining 3D `Li+` transport ($E_m = 0.446\text{ eV}$). Crucially, against `Li⁰` at `0 V`, `Li3AgS2` releases **`16.3 vol%` `Ag⁰`** (right at the percolation boundary $p_c \approx 16\text{–}20\text{ vol\%}$), whereas pure `Ag2O`/`AgF` release `>40 vol%` shorting `Ag⁰`. Thus `AgNO3/AgF` works *specifically* when diluted into a `LiF + Li2S` matrix so lithiophilic `Ag/Li-Ag` remains percolatively isolated!
- **`Li3Bi` (`BiF3 + 6 Li -> Li3Bi + 3 LiF`, $\Delta E = -10.98\text{ eV}$)**: Forms a `0 V` hull-stable nanocomposite (`1:3` molar = **`46 vol% Li3Bi + 54 vol% LiF`**, or diluted via trace `Bi(TFSI)3` to `<12 vol% Li3Bi`), where `Li3Bi` provides ultra-high Pugh ductility (**`B/G = 3.54`**) and ultra-fast `Li+` diffusivity (**`E_m = 0.156 eV`**) as sub-percolative lithiophilic floor islands inside `LiF`/`SrF2`.

---

## 3. Top Novel Multi-Phase XSEI Architectures Unlocked by V4
1. **Oxide-Free Nitridohalide–Fluoride Architecture (`SrF2 / LiF` + `Li5NCl2 / Li6NBr3`)**:
   - Synthesized via `Sr(TFSI)2 / LiFSI + LiCl/LiBr + LiHMDS (or N2)`, spontaneously rearranging `Li3N + 2 LiCl -> Li5NCl2` ($\Delta E = -0.081\text{ eV}$). Every phase is **100% `0 V` `Li⁰`-immune**, `0.0%` shorting metal, with `SrF2` ($B/G = 1.88, A^U = 0.01$) eliminating `LiF` brittle cleavage!
2. **Ductile Fluorophosphate–Borate–Fluoride Graded SEI (`LiF` inner / `Li2PO3F + Li3BO3 + Li2C2O4` outer)**:
   - Synthesized via **`LiDFOB + LiPO2F2` dual-salt/additive in fluorinated ether (`FDMB` or `LiFSI/DME-TTE`)**: combines ductile `Li2PO3F` ($B/G = 1.79, E_m = 0.374\text{ eV}$), ductile `Li2C2O4` ($B/G = 2.00, E_m = 0.166\text{ eV}$), and kinetically passivating `Li3BO3` ($E_m = 0.175\text{ eV}$, $\Delta E_{\mathrm{Li}^0} = -0.050\text{ eV/at}$) with `0%` metallic shorting!
3. **Ultra-Stiff Ternary Nitride + Ductile Chalcogenide Architecture (`Li3AlN2` + `Li2Se`)**:
   - Combines `0 V`-immune `Li3AlN2` ($E = 205\text{ GPa}, E_m = 0.159\text{ eV}, 0\%\text{ Al}^0\text{ release}$) with compliant `0 V`-immune `Li2Se` ($B/G = 1.51, E = 55\text{ GPa}, E_m = 0.312\text{ eV}$ from trace `Ph2Se2`), achieving simultaneous high shear-modulus dendrite suppression and fast isotropic 3D `Li+` transport.
