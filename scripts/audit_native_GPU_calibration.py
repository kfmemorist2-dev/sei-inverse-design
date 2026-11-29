"""Recompute the dedicated GPU native calibration from the retained quantum output."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import zipfile
import numpy as np
from native_elastic_contract import read_native_tensor,assess_tensor
from run_bulk_pilot import parse_static
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--folder',type=Path,default=ROOT/'results/native_GPU_elastic_qualification_V100_v1')
    folder=parser.parse_args().folder
    certificate=json.loads((folder/'native_elastic_workflow_approved_v1.json').read_text())
    if hashlib.sha256((folder/'result.json').read_bytes()).hexdigest()!=certificate['calibration_report_sha256']:
        raise ValueError('Calibration certificate/report binding differs')
    result=json.loads((folder/'result.json').read_text());row=result['results'][0]
    backend=json.loads((folder/'backend_approval.json').read_text())
    if certificate['binary_sha256']!=backend['binary_sha256'] or certificate['accepted'] is not True or backend.get('accepted') is not True:
        raise ValueError('Calibration executable approval differs')
    with zipfile.ZipFile(folder/'Li2S_raw.zip') as z, tempfile.TemporaryDirectory() as temp:
        if 'OpenACC runtime initialized' not in z.read('vasp.stdout').decode(errors='replace'):
            raise ValueError('Actual native GPU runtime initialization missing')
        p=Path(temp)
        for name,digest in [('OUTCAR',row['native_OUTCAR_sha256']),('vasprun.xml',row['XML_sha256'])]:
            payload=z.read(name)
            if hashlib.sha256(payload).hexdigest()!=digest:raise ValueError('Native quantum output differs')
            (p/name).write_bytes(payload)
        parse_static(p)
        quantum=charge_and_result(p)
        if quantum['charge_e']!=0 or quantum['NELECT']!=12:raise ValueError('Actual calibration charge/electron count differs')
        tensor=read_native_tensor(p/'OUTCAR')
        if not np.allclose(tensor,row['Cij_GPa'],rtol=0,atol=1e-8):raise ValueError('Reported Cij differs')
        reference=ROOT/'deployment/native_GPU_elastic_qualification_v1/Li2S/reference_CPU_OUTCAR'
        source=row.get('source_record')
        if source is None:
            manifest=ROOT/'deployment/native_GPU_elastic_qualification_v1/manifest.json'
            if hashlib.sha256(manifest.read_bytes()).hexdigest()!=result.get('package_manifest_sha256'):
                raise ValueError('Main-node calibration source package fingerprint differs')
            source=json.loads(manifest.read_text())['records'][0]
        if hashlib.sha256(reference.read_bytes()).hexdigest()!=source['source_CPU_OUTCAR_sha256']:
            raise ValueError('CPU reference output differs')
        comparison=assess_tensor(read_native_tensor(reference),tensor,.005,.1)
        if not comparison['accepted'] or row['actual_GPU_execution_observed'] is not True:
            raise ValueError('Native GPU calibration failed')
    observation_file=folder/'GPU_use.json'
    gpu_observed=False
    if observation_file.exists():
        for sample in json.loads(observation_file.read_text()):
            for match in sample.get('matching_actual_binary_processes',[]):
                fields=[s.strip() for s in match['gpu'].split(',')]
                gpu_observed |= len(fields)==3 and float(fields[1])>0 and float(fields[2])>256
    else:
        observation_file=folder/'Li2S_GPU_use.json'
        for sample in json.loads(observation_file.read_text()):
            fields=[s.strip() for s in sample['sample'].split(',')]
            gpu_observed |= len(fields)==4 and float(fields[1])>256 and float(fields[2])>0
    if not gpu_observed:raise ValueError('Retained GPU memory/utilization execution evidence absent')
    report=dict(**comparison,binary_sha256=certificate['binary_sha256'],hostname=certificate['hostname'],
        full_native_PBE_workflow_verified=True,workflow=certificate['workflow'],
        GPU_execution_samples_sha256=hashlib.sha256(observation_file.read_bytes()).hexdigest(),
        HSE_certified=False,other_hosts_certified=False,full_phonon_stability_verified=False)
    (folder/'analysis.json').write_text(json.dumps(report,indent=2))
    text=('# 原生PBE弹性流程的CPU/GPU对照\n\n'
        f"同一Li₂S输入和PAW下，完整IBRION=6、ISIF=3、NFREE=2流程的Cij最大差为{comparison['maximum_absolute_difference_GPa']:.6f} GPa，张量相对差{comparison['relative_tensor_difference']:.8f}；满足预设0.1 GPa和0.5%门槛。\n\n"
        f"已从实际OUTCAR重新解析张量，并核对CPU参考、GPU XML/OUTCAR、报告与证书哈希；所有电子步收敛，实际q=0/NELECT12。证书仅覆盖{certificate['hostname']}及指定二进制的标量非自旋PBE原生流程。\n\n"
        '有限位移末态的力不是未位移平衡结构的残余力。该对照没有认证HSE或其他主机，也不证明材料的全布里渊区动力学稳定性。\n')
    (folder/'analysis.md').write_text(text,encoding='utf-8')
    print(json.dumps(report))


if __name__=='__main__':main()
