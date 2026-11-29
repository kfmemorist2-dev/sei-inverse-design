from pathlib import Path
from unittest.mock import patch
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import bundle_checkpoint


class CheckpointBundleTests(unittest.TestCase):
    def test_targeted_strain_archive_requires_closed_bound_raw_and_excludes_paw(self):
        import hashlib
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);case='gamma_phosphate_finite_strain_GPU_v1';work=root/'campaigns'/case/'point_23/job_1';leaf=work/'relax';leaf.mkdir(parents=True)
            (work/'status.json').write_text(json.dumps(dict(stage='actual_GPU_fixed_cell_ionic_relaxation')))
            (leaf/'vasprun.xml').write_bytes(b'synthetic closed XML');(leaf/'CONTCAR').write_bytes(b'synthetic geometry');(leaf/'POTCAR').write_bytes(b'excluded fixture')
            (work/'point_result.json').write_text(json.dumps(dict(index=23,point_force_accepted=True,XML_sha256=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest(),CONTCAR_sha256=hashlib.sha256((leaf/'CONTCAR').read_bytes()).hexdigest())))
            with patch.dict(os.environ,SLURM_JOB_ID='archive_test'):
                with self.assertRaises(ValueError):bundle_checkpoint.archive_closed_strain_point(root,case,23,1)
                (work/'status.json').write_text(json.dumps(dict(stage='strain_point_complete')));(leaf/'completed.json').write_text('{}')
                result=bundle_checkpoint.archive_closed_strain_point(root,case,23,1)
            with zipfile.ZipFile(result['archive']) as z:names=z.namelist()
            self.assertTrue(any(n.endswith('/vasprun.xml') for n in names));self.assertFalse(any(n.endswith('/POTCAR') for n in names))

    def test_softmode_scan_retains_closed_static_not_active_raw(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'campaigns/bulk_pilot_v1').mkdir(parents=True)
            for index,closed in [(0,True),(1,False)]:
                work=root/'campaigns/alpha_Li3N_softmode_GPU_v1'/f'point_{index:02d}/job_test';leaf=work/'static';leaf.mkdir(parents=True)
                (work/'status.json').write_text(json.dumps(dict(stage='softmode_static_complete' if closed else 'actual_GPU_softmode_static')))
                (leaf/'OUTCAR').write_text('synthetic fixture');(leaf/'POTCAR').write_text('excluded fixture')
                if closed:(leaf/'completed.json').write_text('{}')
            with patch.object(bundle_checkpoint,'ROOT',root),patch.dict(os.environ,SLURM_JOB_ID='test'),contextlib.redirect_stdout(io.StringIO()):bundle_checkpoint.main()
            rows=json.loads((root/'bundles/manifest.json').read_text())['archives']
            self.assertEqual(len(rows),2)
            for row in rows:
                self.assertEqual(row['kind'],'DFT_softmode_static_point')
                self.assertEqual(row['phase'],'alpha_Li3N')
                with zipfile.ZipFile(root/'bundles'/row['file']) as z:names=z.namelist()
                self.assertEqual(any(n.endswith('/OUTCAR') for n in names),row['point']=='point_00')
                self.assertFalse(any(n.endswith('/POTCAR') for n in names))

    def test_auxiliary_continuation_keeps_closed_calls_and_skips_active_calls(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'campaigns/bulk_pilot_v1').mkdir(parents=True)
            work=root/'campaigns/auxiliary_energy_continuation_v1/Li3P/job_test';iteration=work/'iteration_000'
            closed=iteration/'relax';active=iteration/'kfine';closed.mkdir(parents=True);active.mkdir()
            (work/'status.json').write_text(json.dumps(dict(stage='actual_GPU_final_kfine')))
            (closed/'completed.json').write_text('{}')
            for leaf in [closed,active]:
                (leaf/'OUTCAR').write_text('synthetic fixture');(leaf/'POTCAR').write_text('excluded fixture')
            with patch.object(bundle_checkpoint,'ROOT',root),patch.dict(os.environ,SLURM_JOB_ID='test'),contextlib.redirect_stdout(io.StringIO()):bundle_checkpoint.main()
            r=json.loads((root/'bundles/manifest.json').read_text())['archives'][0]
            with zipfile.ZipFile(root/'bundles'/r['file']) as z:names=z.namelist()
            self.assertTrue(any(n.endswith('/relax/OUTCAR') for n in names))
            self.assertFalse(any(n.endswith('/kfine/OUTCAR') or n.endswith('/POTCAR') for n in names))

    def test_distinct_finite_campaigns_and_no_licensed_payload(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'campaigns/bulk_pilot_v1').mkdir(parents=True)
            for name in ['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1']:
                work=root/'campaigns'/name/'point_00/job_test';leaf=work/'relax';leaf.mkdir(parents=True)
                (work/'status.json').write_text(json.dumps(dict(stage='strain_point_complete')))
                (leaf/'completed.json').write_text('{}');(leaf/'OUTCAR').write_text('synthetic fixture')
                (leaf/'POTCAR').write_text('excluded fixture');(leaf/'WAVECAR').write_text('excluded fixture')
            with patch.object(bundle_checkpoint,'ROOT',root),patch.dict(os.environ,SLURM_JOB_ID='test'),contextlib.redirect_stdout(io.StringIO()):bundle_checkpoint.main()
            rows=json.loads((root/'bundles/manifest.json').read_text())['archives']
            self.assertEqual({r['phase'] for r in rows},{'Li2CO3','gamma_Li3PO4'})
            self.assertEqual(len({r['file'] for r in rows}),2)
            for r in rows:
                with zipfile.ZipFile(root/'bundles'/r['file']) as z:
                    self.assertTrue(any(n.endswith('/OUTCAR') for n in z.namelist()))
                    self.assertFalse(any(Path(n).name in ['POTCAR','WAVECAR'] for n in z.namelist()))

    def test_terminal_native_failure_preserved_and_live_raw_skipped(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'campaigns/bulk_pilot_v1').mkdir(parents=True)
            for phase,state in [('failed_case','failed_requires_review'),('live_case','actual_GPU_elastic0')]:
                work=root/'campaigns/polymorph_relax_continuation_v1'/phase/'job_test';leaf=work/'elastic0';leaf.mkdir(parents=True)
                (work/'status.json').write_text(json.dumps(dict(stage=state)))
                for name in ['OUTCAR','vasprun.xml','POTCAR','WAVECAR','CHGCAR']:(leaf/name).write_text('synthetic fixture')
            with patch.object(bundle_checkpoint,'ROOT',root),patch.dict(os.environ,SLURM_JOB_ID='test'),contextlib.redirect_stdout(io.StringIO()):bundle_checkpoint.main()
            rows=json.loads((root/'bundles/manifest.json').read_text())['archives']
            for r in rows:
                with zipfile.ZipFile(root/'bundles'/r['file']) as z:names=z.namelist()
                self.assertEqual(any(n.endswith('/OUTCAR') for n in names),r['phase']=='failed_case')
                self.assertFalse(any(Path(n).name in ['POTCAR','WAVECAR','CHGCAR'] for n in names))

    def test_only_closed_image_archives_and_no_licensed_paw(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'campaigns/bulk_pilot_v1').mkdir(parents=True)
            case=root/'campaigns/diffusion_pilot_v1/test'
            endpoint=case/'initial';endpoint.mkdir(parents=True)
            (endpoint/'completed.json').write_text('{}')
            (endpoint/'OUTCAR').write_text('synthetic science')
            (endpoint/'POTCAR').write_text('synthetic excluded')
            image=case/'neb_attempt_test/image01';image.mkdir(parents=True)
            with zipfile.ZipFile(image/'call_00001.zip','w') as stream:
                stream.writestr('INCAR','synthetic input')
            (image/'call_00002.zip').write_bytes(b'PK\x03\x04incomplete')
            with patch.object(bundle_checkpoint,'ROOT',root),patch.dict(os.environ,SLURM_JOB_ID='test'),contextlib.redirect_stdout(io.StringIO()):
                bundle_checkpoint.main()
            manifest=json.loads((root/'bundles/manifest.json').read_text())
            with zipfile.ZipFile(root/'bundles'/manifest['archives'][0]['file']) as stream:
                names=stream.namelist()
            self.assertTrue(any(n.endswith('call_00001.zip') for n in names))
            self.assertFalse(any(n.endswith('call_00002.zip') for n in names))
            self.assertFalse(any(n.endswith('POTCAR') for n in names))
            self.assertTrue(any(n.endswith('OUTCAR') for n in names))


if __name__=='__main__':unittest.main()
