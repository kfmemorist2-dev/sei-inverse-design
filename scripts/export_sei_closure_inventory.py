"""Export per-crystal evidence and reconcile historical Level-1 submission handles."""

import argparse
import hashlib
import json
import re
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"


def accounting_rows(text):
    return [line.split("|", 3) for line in text.splitlines() if "|" in line]


def lookup(rows, parent, index):
    exact = str(parent) if index is None else f"{parent}_{index}"
    for name, raw, state, code in rows:
        if exact == name:
            return dict(job=name, raw_job=raw, state=state, exit_code=code)
    if index is None:
        return None
    for name, raw, state, code in rows:
        match = re.fullmatch(rf"{parent}_\[([0-9,-]+)(?:%\d+)?\]", name)
        if match:
            for interval in match[1].split(","):
                bounds = [int(v) for v in interval.split("-")]
                if bounds[0] <= index <= bounds[-1]:
                    return dict(job=name, raw_job=raw, state=state, exit_code=code, array_index=index)
    return None


def export(accounting):
    rows = accounting_rows(accounting.read_text(encoding="utf-8-sig"))
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        if db.execute("pragma integrity_check").fetchone() != ("ok",):
            raise ValueError("Crystal database integrity check failed")
        targets = dict(db.execute("select formula,category from target_formula order by formula"))
        phases = {}
        for pid, formula, group, state, near, digest in db.execute(
            "select id,formula,spacegroup_number,status,near_equivalent_to,raw_sha256 from single_phase order by formula,id"
        ):
            phases[pid] = dict(formula=formula, spacegroup=group, structure_status=state, near_equivalent_to=near,
                               raw_structure_sha256=digest, requests=[], properties=[])
        stale = []
        for request, pid, level, state, payload in db.execute(
            "select id,single_phase_id,level,status,request_json from calculation_request order by id"
        ):
            entry = dict(id=request, level=level, database_status=state)
            record = json.loads(payload)
            if "runtime_requires_refresh" in state:
                submitted = record.get("recovery_submission") or record.get("submission") or {}
                job = submitted.get("Slurm_array_job", submitted.get("Slurm_job"))
                entry["historical_submission"] = lookup(rows, job, submitted.get("array_index"))
                evidence = record.get("Level1_raw_evidence")
                if evidence:
                    path = ROOT / evidence["audit_path"]
                    if hashlib.sha256(path.read_bytes()).hexdigest() != evidence["audit_sha256"]:
                        raise ValueError(f"Raw Level-1 audit digest changed: {pid}")
                    entry["raw_evidence"] = evidence
                    entry["replacement_job"] = lookup(rows, evidence["actual_source_job"], None)
                stale.append(dict(crystal_id=pid, formula=phases[pid]["formula"], **entry))
            phases[pid]["requests"].append(entry)
        for pid, cid, obs, quantity, scope, admitted, src, digest in db.execute(
            """select c.single_phase_id,c.id,o.id,o.quantity,o.quality_scope,o.multiobjective_ranking_admitted,
                      c.source_audit_path,c.source_audit_sha256 from property_observation o
               join calculation_record c on o.calculation_id=c.id where c.single_phase_id is not null order by o.id"""
        ):
            phases[pid]["properties"].append(dict(calculation=cid, id=obs, quantity=quantity, scope=scope,
                                                   ranking_admitted=bool(admitted), source=src, source_sha256=digest))
        counts = {t: db.execute(f"select count(*) from {t}").fetchone()[0] for t in
                  ("target_formula", "single_phase", "interface", "composite", "calculation_request", "calculation_record", "property_observation")}
        ranking = db.execute("select count(*) from property_observation where multiobjective_ranking_admitted=1").fetchone()[0]
    return dict(database_sha256=hashlib.sha256(DB.read_bytes()).hexdigest(), accounting_sha256=hashlib.sha256(accounting.read_bytes()).hexdigest(),
                counts=counts, structure_states=Counter(p["structure_status"] for p in phases.values()),
                ranking_admitted_observations=ranking, target_formulas={formula: dict(category=category,
                    structure_ids=[pid for pid,p in phases.items() if p["formula"]==formula]) for formula,category in targets.items()},
                historical_requests=stale, crystal_records=phases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("accounting", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(export(args.accounting), indent=2, allow_nan=False)+"\n", encoding="utf-8")
