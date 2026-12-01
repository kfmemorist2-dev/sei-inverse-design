# Dedicated V100 GPU Cluster Elasticity & Convergence Workflows (`412` Files)

Sanitized mirror of `<V100_SERVER_ROOT>/sei_inverse_design` corresponding to Zenodo archive **`09_SEI_V100_Cluster_DFT_Raw.tar.gz`** ([`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)).

## Key Calculation Workflows
- **`scripts/` & `deployment/`**:
  - Native VASP GPU held-out `PK2` finite-strain $C_{ij}$ elastic stiffness parity probes (`queue_heldout_elastic_probe.py`, `native_elastic_contract.py`).
  - High-cutoff (`950–1350 eV`) and dense $k$-point frozen-saddle convergence audits across $\text{Li}_2\text{O}$, $\text{Li}_2\text{S}$ (`3x3x3` supercells), $\text{Li}_3\text{N}$, and $\text{LiF}$.
  - CPU-GPU affinity guards and deterministic VASP input normalizers.
