"""Store the existing matched LiF/Li2S interface comparison at its actual geometries."""
from analyze_matched_adhesion_checkpoint import audit
from crystal_property_ingest import encode, sha


def ingest_matched_adhesion(connection, root):
    report = audit(root)
    out = root / "results/crystal_database_v1"
    audit_path = out / "LiF_Li2S_matched_adhesion_raw_audit.json"
    audit_path.write_text(encode(report) + "\n", encoding="utf-8")
    audit_rel = audit_path.relative_to(root).as_posix()
    audit_sha = sha(audit_path.read_bytes())
    records = report["records"]
    geometry_path = out / "LiF_Li2S_101_101_matched_combined_structure.json"
    geometry_path.write_text(encode(records["combined"]["actual_geometry"]) + "\n", encoding="utf-8")
    interface = "DFT_geometry:LiF_Li2S:101_101:job194832"
    calc = "DFT_DERIVED:rigid_interface_adhesion:LiF_Li2S:194823_194832_194833"
    scope = dict(coherent_vacuum_slab=True, frozen_fragment_coordinates=True, interfaces_separated=1,
                 cutoff_layer_vacuum_convergence_complete=False, fully_relaxed_DFT_minimum=False,
                 thermodynamic_interface_energy_assigned=False, fracture_toughness_assigned=False,
                 multiobjective_ranking_admitted=False, actual_max_force_eV_A=records["combined"]["max_force_eV_A"])
    method = dict(functional="PBE", energy_definition="(E0 LiF + E0 Li2S - E0 combined)/one interface area",
                  actual_INCAR=records["combined"]["actual_INCAR"], actual_kmesh=records["combined"]["actual_kmesh"],
                  source_electrons={case: row["metadata"]["NELECT"] for case, row in records.items()},
                  new_DFT_performed=False)
    connection.execute("INSERT INTO interface VALUES(?,?,?,?,?,?)",
                       (interface, encode(["LiF", "Li2S"]), geometry_path.relative_to(root).as_posix(),
                        sha(geometry_path.read_bytes()), encode(dict(audit=audit_rel, audit_sha256=audit_sha, **scope)),
                        "raw_verified_fixed_geometry_interface_reference"))
    provenance = dict(raw_audit=audit_rel, actual_archive_by_case={case: row["source_archive"] for case, row in records.items()},
                      raw_XML_by_case={case: row["actual_XML_sha256"] for case, row in records.items()},
                      parent_archive=records["combined"]["metadata"]["source_interface_archive"],
                      actual_area_A2=report["area_A2"])
    connection.execute("INSERT INTO calculation_record(id,interface_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)",
                       (calc, interface, "fixed_geometry_matched_interface_separation", encode(method),
                        encode(scope), audit_rel, audit_sha, encode(provenance)))
    for case, row in records.items():
        connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                           (calc + ":" + case, calc, "combined" if case == "combined" else "frozen_fragment_" + case,
                            row["executed_POSCAR_sha256"], encode(row["actual_geometry"])))
    connection.execute("INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
                       (calc + ":work", calc, calc + ":combined", "rigid_interface_work_of_separation_J_m2",
                        encode(report["rigid_work_of_adhesion_pilot_J_m2"]), "J/m^2",
                        "frozen_coherent_interface_matched_fragments", encode(scope), 0))
    return [dict(calculation_id=calc, interface_id=interface, observations=1, source_audit=audit_rel)]
