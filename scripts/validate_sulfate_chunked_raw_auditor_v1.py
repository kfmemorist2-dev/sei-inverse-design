"""Use actual original outputs; negative mutations exist only transiently in memory."""
from pathlib import Path
import argparse,copy,json,zipfile
import xml.etree.ElementTree as ET
from pymatgen.io.vasp import Incar
from audit_sulfate_chunked_Level1_v1 import ROOT,source_preflight,audit_leaf,sha

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite prior validation evidence')
    package,config,original,submission=source_preflight()
    prefix='campaigns/crystal_level1_GPU_v1/Li2SO4_COD1010467/job_195006/'
    old=ROOT/'deployment/crystal_cohort_level1_GPU_v1';old_config=json.loads((old/'manifest.json').read_bytes())
    seed=(old/next(v for v in old_config['materials'] if v['case']=='Li2SO4_COD1010467')['POSCAR']).read_bytes();positive=[];negative={}
    with zipfile.ZipFile(ROOT/original['source_archive_receipt']['local_file']) as z:
        for row in [v for v in original['raw_checks'] if v['label'].startswith(('cut','kspacing_'))]:
            inc=Incar.from_file(package/'template_INCAR');inc.update(ENCUT=row['ENCUT_eV'],IBRION=-1,ISIF=2,NSW=0)
            value,proof,*_=audit_leaf(z,prefix+row['label']+'/',seed,inc,row['kmesh'],config,195006,False,memory_required=False)
            if proof['XML_sha256']!=row['XML_sha256'] or proof['CONTCAR_sha256']!=row['CONTCAR_sha256']:raise ValueError('Actual retained source identity differs')
            positive.append(dict(label=row['label'],actual_source_job=195006,XML_sha256=proof['XML_sha256'],raw_parser_passed=True))
        leaf=prefix+'kspacing_0.16/';inc=Incar.from_file(package/'template_INCAR');xml=z.read(leaf+'vasprun.xml')
        class View:
            def __init__(self,updates):self.updates=updates
            def read(self,name):return self.updates[name] if name in self.updates else z.read(name)
            def namelist(self):return z.namelist()
        def refuse(name,updates=None,expected=seed,memory=False):
            try:audit_leaf(View(updates or {}),leaf,expected,inc,[8,6,5],config,195006,False,memory_required=memory)
            except (ValueError,ET.ParseError) as exc:negative[name]=dict(rejected=True,reason=str(exc));return
            raise AssertionError('Invalid actual-state variant was accepted: '+name)
        for name,key,value in [('wrong_XML_electron_count','NELECT','143'),('wrong_XML_ionic_branch','NSW','8')]:
            tree=ET.fromstring(xml);tree.find("parameters//i[@name='"+key+"']").text=value
            refuse(name,{leaf+'vasprun.xml':ET.tostring(tree)})
        tree=ET.fromstring(xml);calculation=tree.findall('calculation')[0]
        while len(calculation.findall('scstep'))<160:calculation.append(copy.deepcopy(calculation.find('scstep')))
        refuse('unconverged_SCF_step',{leaf+'vasprun.xml':ET.tostring(tree)})
        backend=json.loads(z.read(leaf+'GPU_backend.json'));backend['binary_sha256']='0'*64
        refuse('unapproved_actual_binary',{leaf+'GPU_backend.json':json.dumps(backend).encode()})
        refuse('wrong_restart_input_bytes',expected=seed+b'0 0 0\n')
        refuse('missing_required_memory_record',memory=True)
        refuse('truncated_closed_source_XML',{leaf+'vasprun.xml':z.read(prefix+'relax2/vasprun.xml')[:-200]})
        old_leaf=prefix+'relax2/'
        original_inc=Incar.from_str(z.read(old_leaf+'INCAR').decode())
        try:audit_leaf(z,old_leaf,z.read(old_leaf+'POSCAR'),original_inc,[8,6,5],config,195006,True,memory_required=False)
        except ValueError as exc:
            if 'exceeded 8 ionic' not in str(exc):raise
            negative['actual_original10_ionic_steps_refused_as_new8step_chunk']=dict(rejected=True,reason=str(exc))
        else:raise AssertionError('Original10-step process was mislabeled as a new8-step chunk')
    result=dict(actual_original_static_calls_verified=len(positive),actual_new_recovery_outputs_verified=0,
                actual_original_source_checks=positive,negative_checks=negative,
                negative_variants_only_in_memory=True,scientific_source_files_unchanged=True,
                analyzer_sha256=sha((ROOT/'scripts/audit_sulfate_chunked_Level1_v1.py').read_bytes()),
                full_terminal_recovery_positive_not_yet_available=True,case_admitted=False)
    args.output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(dict(actual_original_static_calls_verified=len(positive),negative_checks_rejected=len(negative),actual_new_recovery_outputs_verified=0)))

if __name__=='__main__':main()
