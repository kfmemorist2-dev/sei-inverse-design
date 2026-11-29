"""Validate the actual tight LiF database extension against its preserved predecessor."""
from pathlib import Path
import argparse,hashlib,json,sqlite3
ROOT=Path(__file__).resolve().parents[1]
CALC='DFT:NEB:LiF_tight_seeded_NEB_P40_v1_20261107'
TABLES={'calculation_record':(22,23),'calculation_geometry':(58,65),'property_observation':(114,117)}
def validate(before_path,after_path):
    out={}
    with sqlite3.connect(before_path) as before,sqlite3.connect(after_path) as after:
        for table,counts in TABLES.items():
            cols=[x[1] for x in after.execute('pragma table_info('+table+')')]
            old={x[0]:x for x in before.execute('select * from '+table)}
            new={x[0]:x for x in after.execute('select * from '+table)}
            if (len(old),len(new))!=counts:raise ValueError('Unexpected extension counts: '+table)
            changes=[]
            for key,row in old.items():
                if key not in new:raise ValueError('Lost existing row: '+key)
                for i,(a,b) in enumerate(zip(row,new[key])):
                    if a==b:continue
                    if cols[i].endswith('_json'):
                        aa,bb=json.loads(a),json.loads(b)
                        if aa==bb:
                            changes.append(dict(id=key,field=cols[i],JSON_serialization_only=True));continue
                        if table=='calculation_record' and cols[i]=='provenance_json':
                            aa.pop('importer_sha256',None);bb.pop('importer_sha256',None)
                            if aa==bb:
                                changes.append(dict(id=key,field=cols[i],only_importer_code_sha_updated=True));continue
                    raise ValueError('Changed existing content: '+table+' '+key+' '+cols[i])
            added=set(new)-set(old)
            expected={CALC} if table=='calculation_record' else ({CALC+':image'+str(i).zfill(2) for i in range(7)} if table=='calculation_geometry' else {CALC+':'+q for q in ['forward_path_barrier_eV','reverse_path_barrier_eV','ordered_image_energies_eV']})
            if added!=expected:raise ValueError('Unexpected new record identities')
            out[table]=dict(before=len(old),after=len(new),added_ids=sorted(added),existing_changes=changes)
        if after.execute('pragma integrity_check').fetchone()[0]!='ok' or after.execute('pragma foreign_key_check').fetchall():raise ValueError('SQLite integrity/FK failure')
        rows=after.execute('select quantity,value_json,numerical_controls_json,multiobjective_ranking_admitted from property_observation where calculation_id=?',(CALC,)).fetchall()
        if len(rows)!=3 or any(x[3]!=0 for x in rows):raise ValueError('Unexpected LiF property/ranking admission')
        raw=json.loads((ROOT/'results/LiF_tight_seeded_NEB_complete_raw_audit_v1.json').read_bytes())
        expected={'forward_path_barrier_eV':raw['forward_barrier_eV'],'reverse_path_barrier_eV':raw['reverse_barrier_eV'],'ordered_image_energies_eV':raw['energies_eV']}
        for quantity,value,numerical,ranking in rows:
            if json.loads(value)!=expected[quantity]:raise ValueError('LiF stored value differs from actual raw audit')
            n=json.loads(numerical)
            if n['frozen_geometry_energy_sensitivity'] is not None or n['size_convergence'] or n['complete_migration_network'] or n['ionic_conductivity_S_cm'] is not None:raise ValueError('Pending controls or transport overclaimed')
    out.update(integrity_and_FK_passed=True,old_property_values_and_geometry_content_unchanged=True,LiF_ranking_admitted=False,LiF_cut_k_controls_pending=True,database_sha256=hashlib.sha256(after_path.read_bytes()).hexdigest(),validator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise FileExistsError('Retain earlier validations')
    result=validate(ROOT/'results/sei_database_before_LiF_tight_path_ingest_20261108.sqlite',ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')
    a.output.write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(dict(passed=True,counts={k:v['after'] for k,v in result.items() if k in TABLES},database_sha256=result['database_sha256'])))
