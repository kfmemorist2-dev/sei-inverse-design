# Dedicated P40 GPU Cluster DFT/NEB Workflows (`316` Files)

Sanitized mirror of `<P40_SERVER_ROOT>/sei_inverse_design` corresponding to Zenodo archive **`08_SEI_P40_Cluster_DFT_Raw.tar.xz`** (`154` raw VASP directories, [`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)).

## Key Calculation Workflows
- **`scripts/` & `deployment/`**:
  - Chunked $\beta\text{-Li}_3\text{N}$ `Wyckoff 2b -> 4f` cross-orbit vacancy escape barrier drivers and strict saddle relaxation schedules.
  - Strict $\text{Li}_3\text{PO}_4$ CI-NEB migration barrier stages and endpoint relaxations.
  - Metallic $\text{Li}$ and $\text{Ag}$ surface slab $k$-mesh/vacuum convergence auditors and multi-objective candidate-set assemblers.
