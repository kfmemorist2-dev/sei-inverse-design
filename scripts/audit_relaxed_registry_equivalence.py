"""Find near-equivalent relaxed registry labels; do not count them as independent tests."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import io
import json
import tarfile
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.analysis.structure_matcher import StructureMatcher

ROOT=Path(__file__).resolve().parents[1]


def main():
    audit=json.loads((ROOT/'results/periodic_binary_elastic_contract_audit.json').read_text())
    by_job=defaultdict(list);structures={}
    for row in audit['results']:by_job[row['source_job']].append(row['case'])
    for job,cases in by_job.items():
        path=ROOT/'results/dedicated_hosts'/(job+'_completed.tar.gz')
        with tarfile.open(path) as archive:
            for case in sorted(cases):
                payload=archive.extractfile(job+'/'+case+'/model_relaxed.extxyz').read()
                atoms=read(io.StringIO(payload.decode()),format='extxyz')
                structures[case]=AseAtomsAdaptor.get_structure(atoms)
    matcher=StructureMatcher(ltol=.005,stol=.01,angle_tol=.2,primitive_cell=False,scale=False,attempt_supercell=False)
    fractions=defaultdict(list)
    for name in structures:fractions[name.rsplit('_registry',1)[0]].append(name)
    comparisons=[];groups=[]
    for fraction,names in sorted(fractions.items()):
        parent={name:name for name in names}
        def find(name):
            while parent[name]!=name:name=parent[name]
            return name
        for a,b in combinations(sorted(names),2):
            sa,sb=structures[a],structures[b]
            result=matcher.get_rms_dist(sa,sb)
            length=((sa.volume+sb.volume)/2/len(sa))**(1/3)
            rms=None if result is None else float(result[0]*length)
            maximum=None if result is None else float(result[1]*length)
            volume_error=abs(sa.volume/sb.volume-1)
            equivalent=bool(rms is not None and rms<=.01 and maximum<=.02 and volume_error<=.005)
            comparisons.append(dict(a=a,b=b,RMS_site_displacement_A=rms,max_site_displacement_A=maximum,
                relative_volume_difference=volume_error,near_equivalent_within_declared_tolerance=equivalent))
            if equivalent:parent[find(b)]=find(a)
        clustered=defaultdict(list)
        for name in names:clustered[find(name)].append(name)
        groups.extend(dict(fraction=fraction,case_labels=sorted(group)) for group in clustered.values())
    report=dict(case_labels=len(structures),near_equivalence_groups=len(groups),groups=groups,comparisons=comparisons,
        max_RMS_A=.01,max_site_A=.02,relative_volume_tolerance=.005,allow_cell_scaling=False,
        exact_all_property_equivalence_proven=False,
        interpretation='Tolerance-based duplicate candidate audit; these labels are not independent chemical/structural validation families')
    (ROOT/'results/periodic_registry_near_equivalence.json').write_text(json.dumps(report,indent=2))
    lines=['# 弛豫后registry结构近似等价检查','',
        f"{len(structures)}个输入标识对应{len(groups)}组近似等价候选；不把输入数目当统计独立样本数。",'',
        '采用物种与晶胞匹配，不允许体积缩放；阈值为RMS≤0.01 Å、最大位移≤0.02 Å、体积差≤0.5%。该检查用于识别重复候选，不能证明所有物性完全相同。','',
        '| 配比标识 | 近似等价组内标识 |','|---|---|']
    for group in groups:lines.append('| '+group['fraction']+' | '+', '.join(group['case_labels'])+' |')
    (ROOT/'results/periodic_registry_near_equivalence.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Registry labels',len(structures),'near-equivalent groups',len(groups))


if __name__=='__main__':main()
