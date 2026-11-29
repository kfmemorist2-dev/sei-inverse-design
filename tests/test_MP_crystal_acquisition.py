import sys,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from pymatgen.core import Structure,Lattice
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import acquire_MP_crystal_catalog as acq


class MPSourceGeometryTests(unittest.TestCase):
    def document(self):
        # Synthetic geometry only; no experimental or DFT label.
        structure=Structure(Lattice.from_parameters(8,9,10,81,92,103),['Li','Li','S','O','O','O'],[[0,0,0],[.2,.1,.3],[.4,.2,.1],[.6,.5,.1],[.1,.7,.5],[.8,.7,.9]])
        return dict(material_id='mp-synthetic',deprecated=False,formula_pretty='Li2SO3',structure=structure.as_dict(),origins=[dict(name='structure',task_id='synthetic-only')])

    def test_actual_composition_and_material_id_required(self):
        d=self.document()
        with self.assertRaises(ValueError):acq.checked_structure(d,'Li2C2O4')
        d['material_id']='../secret'
        with self.assertRaises(ValueError):acq.checked_structure(d,'Li2SO3')
        d=self.document();d['deprecated']=None
        with self.assertRaises(ValueError):acq.checked_structure(d,'Li2SO3')

    def test_CIF_roundtrip_preserves_source_metric_and_sites(self):
        with tempfile.TemporaryDirectory() as tmp,patch.object(acq,'ROOT',Path(tmp)):
            row=acq.export_document(self.document(),'Li2SO3',Path(tmp),dict(synthetic=True))
            self.assertTrue(row['metadata']['CIF_is_derived_export'])
            self.assertFalse(row['metadata']['source_relaxation_functional_independently_resolved'])
            self.assertIn('not_experimental',row['metadata']['source_geometry_kind'])
            self.assertEqual(json.loads((Path(tmp)/row['metadata']['raw_document_path']).read_text()),json.loads(json.dumps(self.document())))

    def test_error_response_does_not_save_reflected_credentials(self):
        key='synthetic-secret-no-real-credential'
        class Response:status_code=401;content=key.encode()
        class Session:
            def get(self,*args,**kwargs):return Response()
        with tempfile.TemporaryDirectory() as tmp,patch.object(acq,'ROOT',Path(tmp)):
            docs,provenance=acq.query_formula(Session(),key,'Li2SO3',Path(tmp))
            self.assertEqual(docs,[]);self.assertFalse(provenance['queries_complete'])
            self.assertFalse(any(key in p.read_text() for p in Path(tmp).glob('*')))

    def test_credential_parser_error_suppresses_secret_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'credential.yaml';p.write_text('MP_API_KEY: [synthetic-secret\n')
            with self.assertRaises(ValueError) as error:acq.credential(config_path=p)
            self.assertNotIn('synthetic-secret',str(error.exception))


if __name__=='__main__':unittest.main()
