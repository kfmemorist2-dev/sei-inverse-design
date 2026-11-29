"""Unrelaxed work of separation, not fracture toughness or relaxed Gc."""
from pathlib import Path
import hashlib
import json
import numpy as np
import zipfile
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
EV_A2_TO_J_M2=16.021766208

def main():
    directory=ROOT/'results/server_bundles'
    manifest=json.loads((directory/'manifest.json').read_text())
    cases={}
    for record in manifest['archives']:
        if record.get('kind') not in ['rigid_cleavage','rigid_cleavage_refinement']:continue
        source=directory/record['file']
        if hashlib.sha256(source.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Archive hash mismatch')
        prefix='campaigns/'+record.get('campaign','cleavage_pilot_v1')+'/'+record['phase']+'/'
        with zipfile.ZipFile(source) as archive:
            result=json.loads(archive.read(prefix+'result.json'))
            raw=archive.read(prefix+'static/vasprun.xml')
            root=ET.fromstring(raw)
            nelm=int(root.find("parameters//i[@name='NELM']").text)
            if any(len(c.findall('scstep'))>=nelm for c in root.findall('calculation')):raise ValueError('SCF failure')
            geometry=root.findall('calculation')[-1].find('structure')
            cell=np.array([[float(x) for x in row.text.split()] for row in geometry.findall("crystal/varray[@name='basis']/v")])
            kpoints=archive.read(prefix+'static/KPOINTS').decode()
            incar=archive.read(prefix+'static/INCAR').decode()
        phase=result['metadata']['phase'];separation=result['metadata']['separation_A']
        cases.setdefault(phase,{})[separation]=dict(result=result,cell=cell,kpoints=kpoints,incar=incar,
            source_archive=record['file'],XML_sha256=hashlib.sha256(raw).hexdigest())
    rows=[]
    for phase,stages in sorted(cases.items()):
        if not {0.,4.,6.}.issubset(stages):raise ValueError('Incomplete separation series')
        zero=stages[0.];meta=zero['result']['metadata'];points=[]
        for separation,row in sorted(stages.items()):
            if not np.allclose(row['cell'],zero['cell'],atol=1e-7) or row['kpoints']!=zero['kpoints'] or row['incar']!=zero['incar']:
                raise ValueError('Cell or numerical protocol changed across cleavage series')
            m=row['result']['metadata']
            if m['atoms']!=meta['atoms'] or abs(m['area_A2']-meta['area_A2'])>1e-7:
                raise ValueError('Cleavage area/composition mismatch')
            delta=row['result']['energy_eV']-zero['result']['energy_eV']
            points.append(dict(separation_A=separation,energy_difference_eV=delta,
                work_of_separation_J_m2=delta/meta['area_A2']*EV_A2_TO_J_M2,
                source_archive=row['source_archive'],XML_sha256=row['XML_sha256']))
        change=abs(points[-1]['work_of_separation_J_m2']-points[-2]['work_of_separation_J_m2'])
        rows.append(dict(phase=phase,hkl=meta['hkl'],area_A2=meta['area_A2'],points=points,
            last_gap_change_J_m2=change,last_gap_pair_A=[p['separation_A'] for p in points[-2:]],
            fracture_toughness=None,relaxed_Gc_J_m2=None,production_fracture_label_admitted=False,
            interpretation='One internal separation: W=(E_separated-E_intact)/A. Two new faces are already included; do not divide W by two.',
            pending_checks=['Slab thickness','k mesh','vacuum','larger gap if residual persists','ionic relaxation and irreversible damage']))
    report=dict(materials=rows,scope='Rigid fixed-cell neutral cleavage pilot only',
        no_mixture_property_labels=True,no_fracture_toughness_claim=True)
    (ROOT/'results/rigid_cleavage_summary.json').write_text(json.dumps(report,indent=2))
    lines=['# 刚性解理功试算','',
        '| 相与解理面 | 最后间距 / Å | W(较小间距) / J m⁻² | W(最大间距) / J m⁻² | 末两点差 / J m⁻² |',
        '|---|---|---:|---:|---:|']
    for row in rows:
        a,b=row['points'][-2:]
        lines.append(f"| {row['phase']} {row['hkl']} | {row['last_gap_pair_A']} | {a['work_of_separation_J_m2']:.5f} | {b['work_of_separation_J_m2']:.5f} | {row['last_gap_change_J_m2']:.5f} |")
    lines.extend(['','定义为同一固定晶胞内一个中间裂面的能量增量除以裂面面积；已经计入两个新表面，不能再次除以 2。所有点保留原子数、晶胞、k 点、INCAR，SCF 已核查。',
        '', '这是刚性、未弛豫、有限厚度 slab 的解理功。不是断裂韧性、真实损伤临界释放率或塑性延展性；尚须检查厚度、真空、k 点及裂面弛豫。'])
    (ROOT/'results/rigid_cleavage_summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    for row in rows:print(row['phase'],row['points'][-1]['work_of_separation_J_m2'],'J/m2 rigid, residual',row['last_gap_change_J_m2'])

if __name__=='__main__':main()
