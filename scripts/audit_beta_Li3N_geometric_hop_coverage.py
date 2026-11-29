"""Audit β-Li3N geometric connectivity while the class-0 endpoint is revised."""

import json
from itertools import combinations

from audit_phosphate_hop_coverage import ROOT, archived_parent, checked_edges
from collect_carbonate_NEB_terminal_v1 import sha
from periodic_graph_contract import periodic_connectivity


RESULTS = ROOT / "results"
OUT = RESULTS / "beta_Li3N_geometric_hop_coverage_v1.json"
REQUESTS = RESULTS / "polymorph_Li_hop_requests_v1/requests.json"
DIRECTION = RESULTS / "beta_direction_probe_raw_20261117/raw_directional_audit.json"
PATH = RESULTS / "beta_Li3N_NEB_raw_20261115/independent_path_raw_audit.json"
ESCAPE = RESULTS / "beta_Li3N_negative_direction_escape_GPU_v1_submission.json"


def main():
    source, = (r for r in json.loads(REQUESTS.read_bytes())["phases"] if r["phase"] == "beta_Li3N_ideal")
    if sha((ROOT / source["parent_audit"]).read_bytes()) != source["parent_audit_sha256"]:
        raise ValueError("Parent audit changed")
    parent = archived_parent(source["source_archive"],
        "campaigns/polymorph_relax_continuation_v1/beta_Li3N_ideal/job_194841/relax2/CONTCAR",
        source["parent_CONTCAR_sha256"])
    sites, edges = checked_edges(parent, source, "parent")
    path, probe, submit = (json.loads(p.read_bytes()) for p in (PATH, DIRECTION, ESCAPE))
    if (path["source_job"] != probe["source_path_job"] or path["forward_barrier_eV"] is not None
            or path["reverse_barrier_eV"] is not None or not path["sampled_profile"]["endpoint_is_a_highest_sample"]
            or len(probe["derivatives"]) != 2 or any(
                max(r["energy_curvature_eV_A2"], r["force_curvature_eV_A2"]) >= 0 for r in probe["derivatives"]
            )):
        raise ValueError("Unexpected class-0 endpoint evidence")
    escape_manifest = ROOT / "deployment/beta_Li3N_negative_direction_escape_GPU_v1/manifest.json"
    config = json.loads(escape_manifest.read_bytes())
    if (sha(escape_manifest.read_bytes()) != submit["manifest_sha256"]
            or config["direction_audit_sha256"] != sha(DIRECTION.read_bytes())):
        raise ValueError("Escape submission does not use the audited negative direction")
    cases = []
    for count in range(len(edges) + 1):
        for indices in combinations(sorted(edges), count):
            selected = [edge for class_index in indices for edge in edges[class_index]]
            proof = periodic_connectivity(sites, selected)
            cases.append(dict(class_indices=list(indices), edges=len(selected), connectivity=proof))
    qualifying = [r["class_indices"] for r in cases if r["connectivity"]["single_connected_lifted_periodic_graph"]]
    smallest = [r for r in qualifying if len(r) == len(qualifying[0])]
    without_0 = next(r["connectivity"] for r in cases if r["class_indices"] == [1, 2])
    report = dict(
        scope="Exact integer translation rank and lifted connectivity of the three shortest enumerated "
              "geometric classes in ideal fully occupied beta-Li3N. Longer hops, experimental nonstoichiometry "
              "and kinetic connectivity are separate questions.",
        source_hashes={p.relative_to(ROOT).as_posix(): sha(p.read_bytes()) for p in (REQUESTS, DIRECTION, PATH, ESCAPE)},
        parent_archive=source["source_archive"], parent_CONTCAR_sha256=source["parent_CONTCAR_sha256"],
        minimum_geometric_3D_class_sets=smallest,
        verified_kinetic_class_indices=[], class0_required_in_all_enumerated_geometric_3D_sets=all(0 in group for group in qualifying),
        classes_1_and_2_geometric_3D=without_0["single_connected_lifted_periodic_graph"],
        class0_escape_Slurm_job=submit["job"], classes=cases,
        ionic_conductivity_S_cm=None, absolute_transport_admitted=False,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in cases:
        print(row["class_indices"], [item["periodic_translation_rank"] for item in row["connectivity"]["components"]],
              row["connectivity"]["single_connected_lifted_periodic_graph"])


if __name__ == "__main__":
    main()
