# Phase-1 M4: metal-surface k/vacuum/thickness convergence audit (staged 2026-11-28)

Closes the recorded Phase-1 gap "contact_validation_status: production_admission_pending
_k_and_vacuum_audits" / metal pilot status "complete_requires_k_vacuum_thickness_convergence_audit"
for the Li contact-stability (M4) evidence: production-admits Li/Ag low-index surface energies
from raw VASP statics (no literature substitution).

## Pipeline stage (additive; audited release/regen drivers untouched)
1. PREP (CPU, DONE 2026-11-28 on P40): scripts/prepare_metal_surface_conv_audit_v1_20261128.py
   -> deployment/phase1_metal_surface_conv_audit_20261128/{Li,Ag}/<case>_<variant>/  (30 statics:
   per Li_100/110/111, Ag_100/110/111: k7, k9, vac12, vac20, thick4). Protocol mirrors pilot slabs
   (ENCUT 700, EDIFF 1e-6, GGA Pe, NSW 0, ISMEAR 1, SIGMA 0.2). k-variant POSCARs byte-identical
   to pilot geometry (SHA-verified all 6 cases); geometry variants via ASE surface() (layers 3->4,
   vacuum 15->12/20 A). manifest.json sha256-provenanced. Input tree is P40-local (derives from
   P40-only reference_metal_DFT_P40_v1_20261106), reproducible via the prep script.
2. RUN (GPU, after 2026-12-01 release + empty aiuser queue): deployment/metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch
   (validated with sbatch --test-only: start ~2026-12-01T09:26:35Z). Submitter:
   deployment/submit_m4_surface_audit_20261201_v1.sh (guards queue-empty; idempotent jobids log;
   --check-only verified WAIT while 507 runs). Writes queue/phase1_metal_surface_conv_audit_20261128/status.json + cases.jsonl.
3. ANALYZE (CPU, post-GPU): scripts/analyze_metal_surface_conv_audit_v1_20261128.py
   --project <ROOT> --out results/phase1_metal_surface_conv_audit_20261128
   -> results/phase1_metal_surface_conv_audit_20261128.{json,csv,md}; per-case k/vac/thick
   convergence deltas vs provisional tolerances (k<=0.02, vac<=0.02, thick<=0.05 J/m2) and
   production_admitted flags. Future evidence-matrix update (S6) consumes these on admission.

## Energy convention (pilot-compatible, verified)
- bulk E0/atom = last "free energy TOTEN" / natoms (== reference_metal result.json, checked delta=0)
- slab E = ase vasp-out get_potential_energy() == final energy(sigma->0) (== pilot surface result.jsons)
- Verified: analyzer reproduces all 6 pilot surface energies EXACTLY (worst |d| = 0.000e+00 J/m2):
  Li_100 0.532001, Li_110 0.532810, Li_111 0.617975, Ag_100 0.844450, Ag_110 0.881858, Ag_111 0.764595.

## Hashes (3-way matched P40/V100/local, 2026-11-28)
- prepare_metal_surface_conv_audit_v1_20261128.py       cd5f800b48dd08d78bdc264b0cf2b97be8e63252fdf4e1911c878b249a26dd0e
- analyze_metal_surface_conv_audit_v1_20261128.py       c0ded0fe4c85702b9a87ca0e58e0c53c913a97b1ecd166bf1119a326e7648b1a
- metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch    cdef59fb87dabce0d99187c098c8803c6ceb573dba02472ded0e506ecf074645
- submit_m4_surface_audit_20261201_v1.sh                 6c7a7a2df3db5ebb059d8bb9d448f2cdb16b6f76692a268eb962e1147c267dfb
- staged manifest.json                                   bacbf0050e41e87254e939077497711a6ce5ed50388219db4bed08da1c50c08c