"""Audit the eight seed phases, two tracked polymorphs, and metallic references."""

import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATABASE = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT = ROOT / "results/core_SEI_database_coverage.json"
PHASES = {
    "LiF": "COD:9008667", "Li2S": "COD:9009060", "AgF": "COD:9008598",
    "Ag2S": "COD:9011414", "Li2O": "COD:9009059", "alpha-Li3N": "COD:1544904",
    "Li2CO3": "COD:9008283", "SG31-Li3PO4": "COD:9012500",
    "beta-Li3N-ideal": "project_polymorph:beta_Li3N_ideal", "gamma-Li3PO4": "COD:9011924",
    "Li-reference": "COD:9008542", "Ag-reference": "COD:9008459",
}
FAMILIES = {
    "elasticity": ("E_GPa",),
    "vacancy_path": ("forward_barrier_eV", "forward_path_barrier_eV"),
    "Li_contact_witness": ("chosen_Li_reduction_energy",),
    "sampled_electronic_gap": ("integer_filling_indirect_gap_eV",),
    "rigid_cleavage": ("rigid_work_of_separation_J_m2",),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source_hashes = {}
    data = {}
    with closing(sqlite3.connect(DATABASE.as_uri() + "?mode=ro", uri=True)) as db:
        if db.execute("PRAGMA integrity_check").fetchall() != [("ok",)] or db.execute("PRAGMA foreign_key_check").fetchall():
            raise ValueError("Crystal database integrity check failed")
        for phase, phase_id in PHASES.items():
            if db.execute("SELECT id FROM single_phase WHERE id = ?", (phase_id,)).fetchone() != (phase_id,):
                raise ValueError(f"Core phase missing: {phase_id}")
            matches = db.execute(
                """SELECT r.id, r.source_audit_path, r.source_audit_sha256, o.geometry_id,
                          o.quantity, o.value_json, o.unit, o.quality_scope, o.multiobjective_ranking_admitted
                   FROM calculation_record AS r JOIN property_observation AS o ON r.id = o.calculation_id
                   WHERE r.single_phase_id = ? ORDER BY o.quantity, r.id, o.geometry_id""", (phase_id,),
            ).fetchall()
            groups = {name: [] for name in FAMILIES}
            for calc, path, digest, geometry, quantity, value, unit, scope, admitted in matches:
                group = next((name for name, quantities in FAMILIES.items() if quantity in quantities), None)
                if group is None:
                    continue
                if path not in source_hashes:
                    source_hashes[path] = sha(ROOT / path)
                if source_hashes[path] != digest:
                    raise ValueError(f"Source audit differs: {calc}")
                groups[group].append(dict(calculation_id=calc, geometry_id=geometry, quantity=quantity,
                                          value=json.loads(value), unit=unit, quality_scope=scope,
                                          source_audit=path, ranking_admitted=bool(admitted)))
            data[phase] = dict(phase_id=phase_id, observations=groups)
    counts = {family: sum(bool(row["observations"][family]) for row in data.values()) for family in FAMILIES}
    report = dict(
        scope="Typed observations for the named crystal IDs in the current SQLite snapshot. "
              "Empty groups describe database coverage, including inapplicable quantities where relevant. "
              "A numerical elasticity record, a specified vacancy path, a chosen 0 K reaction, a sampled gap, "
              "and a cleavage observation each have only their recorded scope.",
        database_sha256=sha(DATABASE), source_audit_hashes=source_hashes,
        phase_counts_with_at_least_one_typed_observation=counts, phases=data,
        full_multiobjective_admission_count=sum(record["ranking_admitted"] for row in data.values()
                                               for records in row["observations"].values() for record in records),
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(counts, "admitted observations", report["full_multiobjective_admission_count"])


if __name__ == "__main__":
    main()
