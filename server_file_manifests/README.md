# Multi-Cluster File-Path Manifests (`153,758` Paths) & Archive Checksums

To enable peer reviewers to locate any individual `OUTCAR`, `vasprun.xml`, `POSCAR`, or workflow log without downloading all `4.38 GB` first:
- **`00_SEI_ZENODO_CATEGORY_DIRECTORY_INDEX.json`**: Maps each of the `107` main-server campaign directories to its exact Zenodo `.tar.gz` archive (`02_`–`06_`).
- **`00_SHA256SUMS_ALL_CATEGORIES.txt`**: Full `SHA-256` checksums and sizes for all categorized Zenodo files ([`10.5281/zenodo.24719156`](https://doi.org/10.5281/zenodo.24719156)).
- **`MAIN_SERVER_DIRECTORY_SUMMARY_107_CAMPAIGNS.json`** & **`MAIN_SERVER_ALL_132763_FILE_PATHS.tsv`**: Complete file-level path and byte-size inventory of the primary HPC server.
- **`P40_CLUSTER_PROJECT_FILE_PATHS.tsv`** (`16,040` paths) & **`V100_CLUSTER_PROJECT_FILE_PATHS.tsv`** (`4,955` paths): Complete file-level inventories of the dedicated P40 (`08_`) and V100 (`09_`) GPU clusters.
