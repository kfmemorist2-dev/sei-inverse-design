"""Synthetic orchestration tests, never a DFT result or a GPU certification."""
from pathlib import Path
import hashlib,io,json,os,sys,tarfile,tempfile,unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import run_crystal_cohort_level1_GPU_v1 as driver
from ase import Atoms
from ase.io import write
import numpy as np


class DriverTests(unittest.TestCase):
    def exercise(self,converge):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);package=root/'package';package.mkdir();(package/'driver.py').write_text('# synthetic fixture')
            atoms=Atoms('LiCl',positions=[[0,0,0],[2,2,2]],cell=[4,4,4],pbc=True)
            write(package/'POSCAR',atoms,format='vasp')
            metadata=[];archive=root/'synthetic_paw.tar.gz'
            with tarfile.open(archive,'w:gz') as tar:
                for species,element,z in [('Li_sv','Li',3),('Cl','Cl',7)]:
                    payload=('SYNTHETIC TEST FIXTURE '+species).encode();item=tarfile.TarInfo(species+'/POTCAR');item.size=len(payload);tar.addfile(item,io.BytesIO(payload))
                    metadata.append(dict(species=species,ZVAL=z,ENMAX_eV=100,TITEL='PAW_PBE '+species+' 01Jan2000',sha256=hashlib.sha256(payload).hexdigest()))
            entry=dict(case='synthetic_LiCl',POSCAR='POSCAR',species_order=['Li','Cl'],PAW_metadata=metadata,NELECT=10,atoms=2)
            manifest=dict(materials=[entry],PAW_archive=str(archive),files={},cutoffs_eV=[650,750,850],required_GPU_binary_sha256='synthetic_binary')
            (package/'manifest.json').write_text(json.dumps(manifest));approval=root/'approval.json';approval.write_text(json.dumps(dict(accepted=True,binary_sha256='synthetic_binary')))
            calls=[]
            def fake_run(folder,source,potcar):
                calls.append(folder.name)
                (folder/'CONTCAR').write_bytes(source.read_bytes())
                (folder/'OUTCAR').write_bytes(b'General timing and accounting')
                (folder/'vasp.stdout').write_bytes(b'OpenACC runtime initialized')
                text='<modeling><atominfo><array name="atomtypes"><field>atomspertype</field><field>element</field><field>valence</field><field>pseudopotential</field><set>'
                for element,p in zip(['Li','Cl'],metadata):text+=f'<rc><c>1</c><c>{element}</c><c>{p["ZVAL"]}</c><c>{p["TITEL"]}</c></rc>'
                (folder/'vasprun.xml').write_text(text+'</set></array></atominfo></modeling>')
                cut=float(next(line.split('=')[1] for line in (folder/'INCAR').read_text().splitlines() if line.startswith('ENCUT')))
                return dict(energy_eV=-1 if converge else cut*.01,stress_GPa=[[0]*3]*3,max_force_eV_A=0,ionic_steps=1,electronic_converged=True)
            env=dict(SLURM_JOB_ID='123',SLURM_ARRAY_TASK_ID='0',CUDA_VISIBLE_DEVICES='synthetic',SEI_VASP_GPU_APPROVAL=str(approval))
            q=dict(charge_e=0,NELECT=10,forces_eV_A=np.zeros((2,3)))
            with patch.dict(os.environ,env),patch.object(driver,'ROOT',root),patch.object(driver,'__file__',str(package/'driver.py')),patch.object(driver,'run',side_effect=fake_run),patch.object(driver,'charge_and_result',return_value=q):
                driver.main()
            work=root/'campaigns/crystal_level1_GPU_v1/synthetic_LiCl/job_123'
            return json.loads((work/'status.json').read_text()),json.loads((work/'result.json').read_text()) if (work/'result.json').exists() else None,calls

    def test_provisional_success_requires_independent_raw_audit(self):
        state,result,calls=self.exercise(True)
        self.assertEqual(state['stage'],'closed_parent_requires_independent_raw_audit')
        self.assertTrue(result['provisional_parent_and_controls_passed'])
        self.assertFalse(result['DFT_property_admitted'])
        self.assertIsNone(result['energy_above_hull_eV_atom'])
        self.assertEqual(len(calls),8)

    def test_failed_convergence_never_starts_relaxation(self):
        state,result,calls=self.exercise(False)
        self.assertEqual(state['stage'],'requires_more_cutoff_convergence')
        self.assertIsNone(result)
        self.assertFalse(any('relax' in call for call in calls))
