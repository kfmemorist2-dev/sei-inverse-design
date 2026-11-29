"""Add outer-layer and interface sensitivity to all expanded inner-layer scenarios."""
import json
import math
import sqlite3
from pathlib import Path

from expand_sei_composite_search import OUT, ROOT


def main():
    target = json.loads((ROOT/"config/sei_inverse_targets_v1.json").read_bytes())
    budget = target["sei_polarization_budget_mV"]/target["current_density_mA_cm2"]
    path = OUT/"expanded_candidates.sqlite"
    records = []
    with sqlite3.connect(path) as db:
        inner_rows = db.execute("SELECT id,topology,nitride,fraction,ASR_z,evidence_json FROM transport_scenario").fetchall()
        db.execute("""CREATE TABLE IF NOT EXISTS film_sensitivity (
            inner_id TEXT NOT NULL, assumed_outer_sigma REAL NOT NULL, assumed_interface_ASR REAL NOT NULL,
            film_ASR REAL NOT NULL, polarization_mV REAL NOT NULL, passes_budget INTEGER NOT NULL,
            PRIMARY KEY(inner_id,assumed_outer_sigma,assumed_interface_ASR))""")
        for key,_,_,_,inner_asr,data in inner_rows:
            outer_nm = json.loads(data)["outer_thickness_nm"]
            for sigma in (1e-7,4e-7,1e-6,1e-5):
                for contacts in (0.,2.,5.):
                    whole = inner_asr+outer_nm*1e-7/sigma+contacts
                    records.append((key,sigma,contacts,whole,whole*target["current_density_mA_cm2"],whole<=budget))
        db.execute("DELETE FROM film_sensitivity")
        db.executemany("INSERT INTO film_sensitivity VALUES (?,?,?,?,?,?)",records)
        shortlist = db.execute("""
          SELECT t.topology,t.fraction, max(f.film_ASR), count(*)
          FROM transport_scenario t JOIN film_sensitivity f ON t.id=f.inner_id
          WHERE json_extract(t.evidence_json,'$.inner_thickness_nm')=80
            AND f.assumed_outer_sigma=4e-7 AND f.assumed_interface_ASR=2
            AND json_extract(t.evidence_json,'$.z_percolates')=1
          GROUP BY t.topology,t.fraction HAVING min(f.passes_budget)=1
          ORDER BY t.fraction,max(f.film_ASR),t.topology
        """).fetchall()
        assert db.execute("pragma integrity_check").fetchone()==("ok",)
    analytic = .875e-9+.125*2.085e-4
    expected = 80e-7/analytic+20e-7/4e-7+2
    assert any(r[0]=="columns" and r[1]==.125 and math.isclose(r[2],expected,rel_tol=1e-8)
               for r in shortlist)
    records_out = [dict(topology=t,nitride_fraction=f,worst_ASR_over_nitride_and_sampled_seeds=r,checks=n)
                   for t,f,r,n in shortlist]
    result=dict(film_scenarios=len(records),scenario_budget_pass=sum(t[-1] for t in records),
                shortlist_conditions=dict(inner_nm=80,outer_nm=20,assumed_outer_sigma_S_cm=4e-7,
                                           assumed_sum_interface_ASR_ohm_cm2=2),
                feasible_on_grid=records_out, measured_outer_material=None,
                scope="Outer layer is a hypothetical third constituent and contact ASR is a scenario parameter. No experimental ranking.")
    (OUT/"film_sensitivity.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(len(records), result["scenario_budget_pass"],records_out[:4])


if __name__=="__main__":
    main()
