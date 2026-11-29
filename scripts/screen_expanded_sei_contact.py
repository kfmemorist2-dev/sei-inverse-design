"""Join raw-audited Li-contact witnesses to quantitative composite designs."""
import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing

from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from screen_sei_inverse_design import ROOT, read_db, reaction_evidence

SOURCE=ROOT/"results/sei_expanded_composite_v2/expanded_candidates.sqlite"
PHASE_DB=ROOT/"results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT=ROOT/"results/sei_contact_screen_20261120"


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()


def bind_geometries(catalog, phases, witnesses):
    """Only propagate a quantitative witness to the same periodic geometry."""
    matcher = StructureMatcher(ltol=1e-5, stol=1e-4, angle_tol=.001,
                               primitive_cell=False, scale=False)
    result = {}
    for phase_id, phase in phases.items():
        hits = witnesses.get(phase["formula"], [])
        if not hits or "calculation" not in phase:
            continue
        geometry_id, digest, geometry = catalog.execute(
            """SELECT id,raw_structure_sha256,structure_json FROM calculation_geometry
               WHERE calculation_id=? AND role='undisplaced_relaxed_parent'""",
            (phase["calculation"],),
        ).fetchone()
        elastic_parent = Structure.from_dict(json.loads(geometry))
        for hit in hits:
            key = (phase_id, hit["calculation"])
            witness_geometry_id, witness_digest, witness_geometry = catalog.execute(
                """SELECT id,raw_structure_sha256,structure_json FROM calculation_geometry
                   WHERE calculation_id=? AND role=?""",
                (hit["calculation"], "reactants:" + hit["formula"]),
            ).fetchone()
            reaction_parent = Structure.from_dict(json.loads(witness_geometry))
            same = matcher.fit(elastic_parent, reaction_parent, symmetric=True)
            result[key] = dict(
                matched_periodic_geometry=bool(same), elastic_geometry_id=geometry_id,
                elastic_raw_structure_sha256=digest, witness_geometry_id=witness_geometry_id,
                witness_raw_structure_sha256=witness_digest,
            )
    return result


def phase_hits(phase, formulas, witnesses, bindings):
    rows = []
    for witness in witnesses.get(formulas[phase], []):
        binding = bindings.get((phase, witness["calculation"]), {})
        same_lineage = witness["phase"] == phase
        scope = ("matched_periodic_geometry" if binding.get("matched_periodic_geometry")
                 else "same_catalog_lineage" if same_lineage else "formula_analogy_only")
        rows.append(dict(witness, exposed_phase=phase, exact_catalog_id=same_lineage,
                         evidence_scope=scope, **binding))
    return rows


def hit_scope(hits):
    for scope in ("matched_periodic_geometry", "same_catalog_lineage", "formula_analogy_only"):
        if any(hit["evidence_scope"] == scope for hit in hits):
            return scope
    return "no_recorded_witness"


def main():
    OUT.mkdir(exist_ok=True)
    witnesses=defaultdict(list)
    for witness in reaction_evidence():
        path=ROOT/witness["source"]
        if sha(path)!=witness["source_sha256"]:
            raise ValueError("Raw witness digest changed")
        if witness["reaction_energy_eV"]<0:
            witnesses[witness["formula"]].append(witness)
    assert "LiOH" in witnesses
    counts=Counter()
    staged=OUT/"contact_flags.next.sqlite"
    if staged.exists():
        raise FileExistsError(staged)
    with closing(read_db(SOURCE)) as source, closing(sqlite3.connect(staged)) as output, output:
        phases=json.loads(source.execute("SELECT value_json FROM metadata WHERE key='elastic_input_evidence'").fetchone()[0])
        with closing(read_db(PHASE_DB)) as catalog:
            formulas=dict(catalog.execute("SELECT id,formula FROM single_phase"))
            bindings=bind_geometries(catalog, phases, witnesses)
        design_formulas={phase: row["formula"] for phase,row in phases.items()}
        registered={phase: phase_hits(phase, design_formulas, witnesses, bindings) for phase in phases}
        rows=[]
        output.executescript("""
            CREATE TABLE candidate_contact(design_id TEXT PRIMARY KEY, topology TEXT,
                exposure_scope TEXT NOT NULL, flagged INTEGER NOT NULL, evidence_json TEXT NOT NULL,
                evidence_scope TEXT NOT NULL);
            CREATE TABLE catalog_phase_contact(phase_id TEXT PRIMARY KEY, formula TEXT NOT NULL,
                flagged INTEGER NOT NULL, evidence_json TEXT NOT NULL, evidence_scope TEXT NOT NULL);
        """)
        for key,mode,data in source.execute("SELECT id,topology,evidence_json FROM mechanical_design"):
            row=json.loads(data)
            ids=row["phases"][:1] if mode=="laminate" else row["phases"]
            scope="Li_face_first_layer" if mode=="laminate" else "possible_surface_exposure_unknown"
            hits=[hit for phase in ids for hit in registered[phase]]
            evidence=hit_scope(hits)
            rows.append((key,mode,scope,evidence=="matched_periodic_geometry",json.dumps(hits),evidence))
            counts[(mode,evidence)]+=1
        output.executemany("INSERT INTO candidate_contact VALUES (?,?,?,?,?,?)",rows)
        catalog_rows=[]
        for phase,formula in formulas.items():
            hits=phase_hits(phase, formulas, witnesses, bindings)
            evidence=hit_scope(hits)
            catalog_rows.append((phase,formula,evidence=="matched_periodic_geometry",json.dumps(hits),evidence))
        output.executemany("INSERT INTO catalog_phase_contact VALUES (?,?,?,?,?)",catalog_rows)
        assert output.execute("pragma integrity_check").fetchone()==("ok",)
        expected={
            "COD:9008958": "same_catalog_lineage",
            "COD:9012500": "matched_periodic_geometry",
        }
        if ("COD:9011924", "DFT_DERIVED:Li_reaction:gamma_Li3PO4_Li_reduction_to_phosphide") in bindings:
            expected["COD:9011924"] = "matched_periodic_geometry"
        assert not bindings[("COD:9011924", "DFT_DERIVED:Li_reaction:Li3PO4_Li_reduction_to_phosphide")][
            "matched_periodic_geometry"]
        for phase,evidence in expected.items():
            assert output.execute("SELECT evidence_scope FROM catalog_phase_contact WHERE phase_id=?",
                                  (phase,)).fetchone()==(evidence,)
    staged.replace(OUT/"contact_flags.sqlite")
    report=dict(source_sha256=sha(SOURCE),crystal_db_sha256=sha(PHASE_DB),
        witness_count=sum(map(len,witnesses.values())),counts={f"{mode}_{evidence}":count
                 for (mode,evidence),count in sorted(counts.items())},
        catalog_evidence_counts=dict(Counter(row[-1] for row in catalog_rows)),
        matched_parent_tolerances=dict(ltol=1e-5,stol=1e-4,angle_deg=.001,scale=False,primitive_cell=False),
        audited_design_phase_bindings=[dict(phase=phase,calculation=calc,**binding)
                                       for (phase,calc),binding in sorted(bindings.items())],
        catalog_phases=len(catalog_rows),liOH_in_numeric_design_pool=any(
            formulas.get(phase)=="LiOH" for phase in phases),
        meaning="A flag requires a selected downhill 0 K witness matched to the elastic parent's periodic geometry. "
                "Other evidence is kept as lineage or formula context. Mixture surface exposure is unknown. "
                "Absence of a witness leaves stability unresolved.")
    (OUT/"summary.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps(report))


if __name__=="__main__":
    main()
