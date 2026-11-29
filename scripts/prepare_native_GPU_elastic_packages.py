"""Frozen CPU-reference inputs for GPU workflow qualification and missing Ag QA."""
from pathlib import Path
import hashlib
import json
import shutil
import zipfile
from pymatgen.io.vasp import Incar,Poscar
from analyze_elastic import read_tensor

ROOT=Path(__file__).resolve().parents[1]


def sha(payload):return hashlib.sha256(payload).hexdigest()


def main():
    bundles=ROOT/'results/server_bundles';catalog=json.loads((bundles/'manifest.json').read_text())['archives']
    jobs=[('Li2S','native_GPU_elastic_qualification_v1','native_elastic_backend_certification',None),
        ('Ag','Ag_native_GPU_halfstep_QA_v1','native_elastic_halfstep_QA',.0075)]
    for phase,name,kind,potim in jobs:
        record=next(r for r in catalog if r['phase']==phase and not r.get('kind'))
        source=bundles/record['file']
        if sha(source.read_bytes())!=record['sha256']:raise ValueError('CPU reference archive differs')
        out=ROOT/'deployment'/name;out.mkdir(exist_ok=False);case=out/phase;case.mkdir()
        prefix='campaigns/bulk_pilot_v1/'+phase+'/'
        with zipfile.ZipFile(source) as archive:
            raw={n:archive.read(prefix+'elastic/'+n) for n in ['INCAR','POSCAR','KPOINTS','OUTCAR','vasprun.xml']}
            paw_metadata=json.loads(archive.read(prefix+'paw_metadata.json'))
            convergence=json.loads(archive.read(prefix+'convergence.json'))
        if not convergence['accepted']:raise ValueError('Parent DFT numerical convergence did not pass')
        for n in ['POSCAR','KPOINTS']: (case/n).write_bytes(raw[n].replace(b'\r\n',b'\n'))
        (case/'reference_CPU_OUTCAR').write_bytes(raw['OUTCAR'])
        (case/'reference_CPU_vasprun.xml').write_bytes(raw['vasprun.xml'])
        reference=read_tensor(case/'reference_CPU_OUTCAR');incar=Incar.from_str(raw['INCAR'].decode())
        if int(incar['IBRION'])!=6 or int(incar['ISIF'])!=3 or int(incar['NFREE'])!=2:raise ValueError('Unexpected CPU workflow')
        original_potim=float(incar['POTIM']);incar.update(NCORE=1,NPAR=1,KPAR=1)
        if potim is not None:incar['POTIM']=potim
        incar.write_file(case/'INCAR');(case/'INCAR').write_bytes((case/'INCAR').read_bytes().replace(b'\r\n',b'\n'))
        poscar=Poscar.from_str(raw['POSCAR'].decode());valence={'Li':3,'S':6,'Ag':11}
        nelect=sum(valence[str(s.specie)] for s in poscar.structure)
        (out/'sei.py').write_bytes((ROOT/'sei.py').read_bytes())
        for metadata in paw_metadata:
            if metadata['species'] not in ['Li_sv','S','Ag']:raise ValueError('Unexpected PAW')
        config=dict(metadata=dict(case=name,phase=phase,charge_e=0,NELECT=nelect,expected_paw_valence=valence),
            records=[dict(endpoint=phase,folder=phase,NELECT=nelect,reference_Cij_GPa=reference.tolist(),
                source_CPU_archive=record,source_CPU_XML_sha256=sha(raw['vasprun.xml']),
                source_CPU_OUTCAR_sha256=sha(raw['OUTCAR']),source_input_sha256={n:sha(raw[n]) for n in ['INCAR','POSCAR','KPOINTS']},
                reference_POTIM=original_potim,executed_POTIM=float(incar['POTIM']))],
            calculation_kind=kind,workflow=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'),
            PAW_source_kind='private_supplement',
            private_PAW_source='potpaw_PBE/Ag/POTCAR' if phase=='Ag' else None,
            expected_PAW_metadata=paw_metadata,
            native_tensor_relative_limit=.005 if phase=='Li2S' else .05,
            native_tensor_difference_denominator='reference' if phase=='Li2S' else 'result',
            native_tensor_maximum_absolute_limit_GPa=.1 if phase=='Li2S' else None,
            native_certificate_file='runtime/native_elastic_workflow_approved_v1.json',
            force_acceptance_eV_A=.025,training_admitted=False,production_transport_admitted=False,
            scope='Host-specific PBE native elastic workflow parity' if phase=='Li2S' else
                'Ag reference halfstep displacement QA, with independently qualified GPU backend')
        if phase=='Li2S':
            config.update(PAW_source_kind='base_runtime',private_PAW_source='parity_inputs/charged_vacancy_endpoint/POTCAR')
        config['files']={str(p.relative_to(out)).replace('\\','/'):sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()}
        (out/'manifest.json').write_text(json.dumps(config,indent=2))
        print(phase,kind,'NELECT',nelect,'cutoff',incar['ENCUT'],'POTIM',incar['POTIM'])


if __name__=='__main__':main()
