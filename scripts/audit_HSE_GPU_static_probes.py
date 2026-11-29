"""Audit closed static HSE outputs; distinguish numerical parity from Fock GPU proof."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import io
import json
import re
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.io.vasp import Incar
from queue_dedicated_DFT_parity import charge_and_result
from run_AgF_hybrid_check import band_edges

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--checkpoint',type=Path,required=True)
    parser.add_argument('--package',choices=['AgF_HSE_static_GPU_probe_v1','AgF_HSE_GPU_profile_v1'],default='AgF_HSE_static_GPU_probe_v1');args=parser.parse_args()
    package=ROOT/'deployment'/args.package
    manifest=json.loads((package/'manifest.json').read_text())
    rows=[]
    with zipfile.ZipFile(args.checkpoint) as archive:
        prefix=next(n[:-len('partial_result.json')] for n in archive.namelist() if n.endswith('/partial_result.json'))
        report=json.loads(archive.read(prefix+'partial_result.json'))
        provenance=json.loads(archive.read(prefix+'provenance.json'))
        if provenance['package']!=manifest:raise ValueError('Actual package provenance differs')
        for row in report['results']:
            case=row['endpoint'];source=next(r for r in manifest['records'] if r['endpoint']==case)
            cpu=package/case
            if hashlib.sha256((cpu/'reference_CPU_vasprun.xml').read_bytes()).hexdigest()!=source['source_CPU_XML_sha256']:raise ValueError('CPU reference changed')
            with zipfile.ZipFile(io.BytesIO(archive.read(prefix+case+'_raw.zip'))) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp)
                for name in ['vasprun.xml','INCAR','POSCAR','KPOINTS']:
                    payload=raw.read(name);(folder/name).write_bytes(payload)
                    expected=row['XML_sha256'] if name=='vasprun.xml' else manifest['files'][case+'/'+name]
                    if hashlib.sha256(payload).hexdigest()!=expected:raise ValueError('Executed input/output fingerprint differs')
                actual=charge_and_result(folder)
                ref_folder=folder/'reference';ref_folder.mkdir()
                (ref_folder/'vasprun.xml').write_bytes((cpu/'reference_CPU_vasprun.xml').read_bytes())
                reference=charge_and_result(ref_folder)
                tree=ET.parse(folder/'vasprun.xml').getroot();ref_tree=ET.parse(ref_folder/'vasprun.xml').getroot()
                incar=Incar.from_file(folder/'INCAR')
                if not incar.get('LHFCALC') or abs(incar['AEXX']-.25)>1e-12 or abs(incar['HFSCREEN']-.2)>1e-12 or incar['ISPIN']!=1:
                    raise ValueError('HSE functional contract differs')
                for result in [actual,reference]:
                    if result['NELECT']!=18 or result['charge_e']!=0:raise ValueError('Actual charge differs')
                de=abs(actual['energy_eV']-reference['energy_eV'])/2
                df=float(np.max(np.abs(actual['forces_eV_A']-reference['forces_eV_A'])))
                ds=float(np.max(np.abs(actual['stress_VASP_kbar']-reference['stress_VASP_kbar']))*.1)
                gap=band_edges(tree)['integer_filling_indirect_gap_eV'];ref_gap=band_edges(ref_tree)['integer_filling_indirect_gap_eV']
                dg=abs(gap-ref_gap)
                text=raw.read('vasp.stdout').decode(errors='replace')
                observations=json.loads(archive.read(prefix+case+'_GPU_use.json'));busy=False
                for sample in observations:
                    values=sample['sample'].strip().split(',')
                    if len(values)>=3 and values[0].strip()==provenance['GPU_UUID']:
                        busy|=float(values[1])>256 and float(values[2])>0
                overall_gpu=busy and 'OpenACC runtime initialized' in text
                fock_kernels=[]
                for block in re.split(r'(?m)^(?=/[^\n]+\.f90\s*$)',text):
                    header=block.splitlines()[0] if block.splitlines() else ''
                    if not re.search(r'/fock[^/]*\.f90\s*$',header,re.I):continue
                    counts=[int(v.replace(',','')) for v in re.findall(r'kernel launched ([\d,]+) times',block)]
                    if sum(counts)>0:fock_kernels.append(dict(source_filename=header.rsplit('/',1)[-1],kernel_launches=sum(counts)))
                limits=manifest['acceptance_thresholds']
                numeric=de<=limits['energy_eV_atom'] and df<=limits['force_eV_A'] and ds<=limits['stress_GPa'] and dg<=limits['sampled_gap_eV']
                rows.append(dict(case=case,energy_difference_eV_atom=de,max_force_component_difference_eV_A=df,
                    max_stress_component_difference_GPa=ds,sampled_gap_eV=gap,sampled_gap_difference_eV=dg,
                    scalar_HSE_static_numerical_parity_passed=bool(numeric),overall_GPU_activity_observed=bool(overall_gpu),
                    profiling_library_missing='profile library libaccprof.so not found' in text,
                    Fock_profiled_GPU_kernels=fock_kernels,
                    Fock_specific_GPU_execution_verified=bool(overall_gpu and fock_kernels),nontrivial_HSE_force_certified=False,
                    native_HSE_workflow_certified=False,XML_sha256=row['XML_sha256']))
    result=dict(checkpoint=str(args.checkpoint),closed_cases=rows,expected_cases=len(manifest['records']),
        all_expected_cases_closed=len(rows)==len(manifest['records']),HSE_GPU_backend_admitted=False,
        limitation='Symmetric fixed PBE geometry has zero reference forces. Fock-specific evidence, if present, is restricted to profiled source-labelled device kernel launches. No nontrivial-force/native-HSE certificate or electronic conductivity.')
    out=ROOT/'results/HSE_GPU_static_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True)
    (out/'analysis.json').write_text(json.dumps(result,indent=2))
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),**result)))


if __name__=='__main__':main()
