"""Evaluate one LiOH reduction witness from independently audited neutral energies."""
import hashlib
import json

from audit_LiH_recovery_20261120 import ROOT, OUT
from audit_closed_level1_GPU_case_v1 import audit_case
from Li_contact_witness_contract import METHOD, reaction_witness


def load(path):
    return json.loads(path.read_bytes())


def main():
    report_path=ROOT/"results/Li_contact_witnesses_v4/job_194897/report.json"
    donor_path=ROOT/"results/Li_contact_transferred_raw_audit_v4_for_database/analysis.json"
    ref_path=ROOT/"results/crystal_Level1_raw_audits/LiOH_COD9008958/job_195114/analysis.json"
    hydride_path=OUT/"audit.json"
    reported=load(report_path)
    donor=load(donor_path)
    assert donor["transferred_raw_audit_passed"]
    assert donor["source_report_sha256"]==hashlib.sha256(report_path.read_bytes()).hexdigest()
    energies={}
    for formula in ("Li","Li2O"):
        phase=reported["energies"][formula]
        raw=next(row for row in donor["energy_records"] if row["phase"]==formula)
        assert raw["source_XML_sha256"]==phase["source_XML_sha256"]
        assert abs(raw["energy_eV_formula"]-phase["energy_eV_formula"])<1e-8
        assert raw["force_eV_A"]<=.005 and raw["stress_GPa"]<=.05
        energies[formula]=phase
    hydroxide=load(ref_path)
    replay=audit_case(ROOT,ref_path.parent/"collection_receipt.json")
    assert all(replay[k]==hydroxide[k] for k in ("final_reference","final_controls","actual_final_static_XML_sha256",
                                                 "raw_level1_parent_and_controls_audit_passed","source_case"))
    assert replay["raw_level1_parent_and_controls_audit_passed"] and all(r["accepted"] for r in replay["final_controls"].values())
    hydride=load(hydride_path)
    assert hydride["accepted_as_bulk_reference"]
    for phase,row,source,units in (("LiOH",replay["final_reference"],replay["source_case"],
                                  replay["source_case"]["atoms"]//3),
                                  ("LiH",hydride["parent"],load(ROOT/"deployment/LiH_residual_stress_recovery_GPU_20261117/manifest.json")["materials"][0],1)):
        assert source["atoms"]==units*(3 if phase=="LiOH" else 2) and units>=1
        max_stress=max(abs(v) for line in row["stress_GPa"] for v in line)
        assert row["max_force_eV_A"]<=.005 and max_stress<=.05
        energies[phase]=dict(chemical_formula=phase,method=METHOD,energy_eV_formula=row["energy_eV"]/units,
            strict_geometry_gate_passed=True,energy_reference_accepted=True,numerical_target_eV_atom=.001,
            paw_sha256={r["species"]:r["sha256"] for r in source["PAW_metadata"]},
            force_eV_A=row["max_force_eV_A"],stress_GPa=max_stress)
    reaction=dict(id="LiOH_on_Li_to_Li2O_LiH",reactants={"LiOH":1,"Li":2},
                  products={"Li2O":1,"LiH":1},must_use_strict_geometry=True)
    result=reaction_witness(reaction,energies)
    paths=(report_path,donor_path,ref_path,hydride_path)
    result.update(energy_references=energies,source_references={
        path.relative_to(ROOT).as_posix():hashlib.sha256(path.read_bytes()).hexdigest() for path in paths})
    (OUT/"LiOH_reaction_witness.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(result["delta_E_eV_reaction"],result["interpretation"])


if __name__=="__main__":
    main()
