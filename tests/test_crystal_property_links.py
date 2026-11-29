"""Reject cross-calculation geometry joins and accidental whole-material admission."""
from pathlib import Path
import sqlite3,sys,unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from build_sei_crystal_database import SCHEMA
from crystal_property_ingest import store_elastic


class PropertyLinksTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(':memory:');self.db.executescript(SCHEMA)
        self.db.execute('INSERT INTO single_phase VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',('phase','Li2O','synthetic','id','path','sha',None,'fixture',1,None,'{}','{}'))
        for ident in ['first','second']:
            self.db.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',(ident,'phase','fixture','{}','{}','p','s','{}'))
        self.db.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',('geometry','first','parent','synthetic_sha','{}'))

    def tearDown(self):self.db.close()

    def test_property_cannot_use_other_calculations_geometry(self):
        with self.assertRaises(sqlite3.IntegrityError):
            self.db.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',('bad','second','geometry','E','1','GPa','fixture','{}',0))
        self.db.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',('good','first','geometry','E','1','GPa','fixture','{}',0))

    def test_calculation_requires_one_parent_entity(self):
        with self.assertRaises(sqlite3.IntegrityError):
            self.db.execute('INSERT INTO calculation_record(id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?)',('orphan','fixture','{}','{}','p','s','{}'))

    def test_verified_single_property_cannot_become_a_global_ranking(self):
        with self.assertRaises(sqlite3.IntegrityError):
            self.db.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',('bad','first','geometry','E','1','GPa','numerically_verified_elastic_only','{}',1))

    def test_positive_elastic_tensor_does_not_hide_known_internal_instability(self):
        import numpy as np
        from pymatgen.core import Lattice,Structure
        structure=Structure(Lattice.cubic(4),['Li','O'],[[0,0,0],[.5,.5,.5]])
        scope=dict(phase='synthetic',gamma_soft_mode_flag=True,full_phonon_stability_verified=False)
        store_elastic(self.db,'gamma_fixture','phase',{},scope,'fixture','sha',{},b'SYNTHETIC',structure,np.eye(6),dict(E_GPa=1),{})
        rows=self.db.execute("SELECT quality_scope,multiobjective_ranking_admitted FROM property_observation WHERE calculation_id='gamma_fixture'").fetchall()
        self.assertTrue(rows)
        self.assertTrue(all(scope=='numerically_verified_elastic_at_Gamma_unstable_parent' and ranking==0 for scope,ranking in rows))
