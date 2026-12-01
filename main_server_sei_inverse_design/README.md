# Main HPC Server Codebase Mirror (`107` Campaigns, `2,289` Files)

This directory mirrors the sanitized codebase and workflow tree from our primary HPC cluster (`<MAIN_SERVER_ROOT>/sei_inverse_design`), cross-referenced against Zenodo raw archives `02_` through `06_` ([`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)).

## Contents
- **`sei.py`**: Unified master CLI entrypoint for crystal registration, VASP campaign preparation, queue management, and strict physical auditing.
- **`scripts/`**: High-throughput input generators (`prepare_*.py`), GPU array/recovery schedulers (`queue_*.py`), electronic bandgap & finite-strain $6 \times 6$ elastic tensor $C_{ij}$ extractors, vacancy/CI-NEB builders, and strict raw-VASP provenance auditors (`audit_*.py`).
- **`campaigns/<campaign_id>/`**: Per-campaign `executed_driver.py`, `executed_preparer.py`, and `executed_analyzer.py` recording the exact parameters used across all `107` campaigns.
- **`models/`**: Machine-learning interatomic potential (`SevenNet`) bulk/elastic parity benchmarks against DFT.
- **`retro_synthesis_v1/`**: Server-side stoichiometric precursor screening and reaction-network utilities.
