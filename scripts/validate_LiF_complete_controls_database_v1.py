"""Verify actual LiF numerical-control attachment changes no scientific values."""
from pathlib import Path
import sqlite3,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
def main():
 before=sqlite3.connect(ROOT/'results/sei_database_before_LiF_complete_controls_20261108.sqlite');after=sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite');calc='DFT:NEB:LiF_tight_seeded_NEB_P40_v1_20261107';changes=[];counts={}
 for table in ['calculation_record','calculation_geometry','property_observation']:
  cols=[x[1] for x in after.execute('pragma table_info('+table+')')];old={x[0]:x for x in before.execute('select * from '+table)};new={x[0]:x for x in after.execute('select * from '+table)}
  if set(old)!=set(new):raise ValueError('Control attachment added or lost observations')
  counts[table]=len(new)
  for key,row in old.items():
   for i,(a,b) in enumerate(zip(row,new[key])):
    if a==b:continue
    field=cols[i]
    if field.endswith('_json'):
     aa,bb=json.loads(a),json.loads(b)
     if aa==bb:continue
     if table=='calculation_record' and field=='provenance_json':
      aa.pop('importer_sha256',None);bb.pop('importer_sha256',None)
      if key==calc:
       for k in ['frozen_checks_path','frozen_checks_sha256','tight_LiF_frozen_controls_actual_identity_audit']:aa.pop(k,None);bb.pop(k,None)
      if aa==bb:changes.append(dict(id=key,field=field));continue
     if table=='property_observation' and field=='numerical_controls_json' and row[1]==calc:
      new_controls=bb.pop('frozen_geometry_energy_sensitivity');aa.pop('frozen_geometry_energy_sensitivity')
      if aa==bb and new_controls['all_expected_calls_closed'] and new_controls['frozen_geometry_energy_sensitivity_accepted']:changes.append(dict(id=key,field=field));continue
    raise ValueError('Unexpected science change: '+key+' '+field)
 if list(counts.values())!=[23,65,117] or after.execute('pragma integrity_check').fetchone()[0]!='ok' or after.execute('pragma foreign_key_check').fetchall():raise ValueError('SQL integrity/count mismatch')
 props=after.execute('select numerical_controls_json,multiobjective_ranking_admitted from property_observation where calculation_id=?',(calc,)).fetchall()
 if len(props)!=3 or any(row[1]!=0 or json.loads(row[0])['size_convergence'] or json.loads(row[0])['complete_migration_network'] or json.loads(row[0])['ionic_conductivity_S_cm'] is not None for row in props):raise ValueError('Global transport overclaimed')
 result=dict(counts=counts,all_existing_values_and_geometries_unchanged=True,documented_provenance_and_LiF_control_changes=changes,LiF_all6_actual_controls_attached=True,global_transport_or_ranking_admitted=False,integrity_and_FK_passed=True,database_sha256=hashlib.sha256((ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite').read_bytes()).hexdigest(),validator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 out=ROOT/'results/LiF_complete_controls_database_validation_20261108.json'
 if out.exists():raise FileExistsError('Preserve prior validation')
 out.write_text(json.dumps(result,indent=2));(ROOT/'results/crystal_database_v1/current_validation.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=='__main__':main()
