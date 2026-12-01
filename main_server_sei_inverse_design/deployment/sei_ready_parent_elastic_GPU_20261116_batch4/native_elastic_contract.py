"""A host/binary/evidence-bound native GPU elasticity certificate, never a Boolean flag."""
from pathlib import Path
import hashlib
import json
import re
import socket
import numpy as np


def read_native_tensor(path):
    text=Path(path).read_text(errors='replace');tail=text.rsplit('TOTAL ELASTIC MODULI (kBar)',1)
    if len(tail)!=2:raise ValueError('No relaxed-ion TOTAL elastic tensor')
    rows=re.findall(r'^[ \t]*(XX|YY|ZZ|XY|YZ|ZX)[ \t]+([^\r\n]+)$',tail[1],re.M)
    values={label:[float(x) for x in numbers.split()] for label,numbers in rows[:6]}
    order=['XX','YY','ZZ','XY','YZ','ZX']
    if set(values)!=set(order) or any(len(v)!=6 for v in values.values()):raise ValueError('Incomplete elastic tensor')
    tensor=np.asarray([values[k] for k in order])*.1
    selection=[0,1,2,4,5,3]
    return tensor[np.ix_(selection,selection)]


def assess_tensor(reference,result,relative_limit,max_absolute_GPa=None,asymmetry_limit_GPa=.1,denominator='reference'):
    a=np.asarray(reference,float);b=np.asarray(result,float)
    if a.shape!=(6,6) or b.shape!=(6,6) or not np.isfinite([a,b]).all() or np.linalg.norm(a)==0:
        raise ValueError('Finite nonzero 6x6 reference/result required')
    if denominator not in ['reference','result']:raise ValueError('Unknown tensor norm convention')
    norm=np.linalg.norm(a if denominator=='reference' else b)
    if norm==0:raise ValueError('Zero comparison tensor norm')
    error=float(np.linalg.norm(a-b)/norm);maximum=float(abs(a-b).max())
    asymmetry=max(float(abs(c-c.T).max()) for c in [a,b])
    minimum=min(float(np.linalg.eigvalsh((c+c.T)/2).min()) for c in [a,b])
    accepted=bool(error<=relative_limit and asymmetry<=asymmetry_limit_GPa and minimum>0
        and (max_absolute_GPa is None or maximum<=max_absolute_GPa))
    return dict(accepted=accepted,relative_tensor_difference=error,maximum_absolute_difference_GPa=maximum,
        maximum_asymmetry_GPa=asymmetry,minimum_symmetric_eigenvalue_GPa=minimum,
        relative_limit=relative_limit,maximum_absolute_limit_GPa=max_absolute_GPa,asymmetry_limit_GPa=asymmetry_limit_GPa,
        relative_difference_denominator=denominator)


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def native_workflow_from_incar_text(text):
    def value(key,default=None):
        found=re.search(r'^\s*'+key+r'\s*=\s*([^!#;\r\n]+)',text,re.M|re.I)
        return found.group(1).strip().upper() if found else default
    for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
        if value(key,'FALSE') in ['T','TRUE','.TRUE.','1']:raise ValueError('Native certificate does not cover '+key)
    if value('GGA')!='PE' or int(value('ISPIN','1'))!=1:raise ValueError('Native certificate requires explicit scalar non-spin PBE input')
    return dict(IBRION=int(value('IBRION','-1')),ISIF=int(value('ISIF','2')),NFREE=int(value('NFREE','2')),XC='PBE')


def require_native_certificate(path,binary_sha256,ibrion=6,isif=3,nfree=2,hostname=None):
    if not path or not Path(path).is_file():raise ValueError('Native GPU elasticity requires a real certificate file')
    certificate=json.loads(Path(path).read_text());host=hostname or socket.gethostname()
    if certificate.get('accepted') is not True or certificate.get('binary_sha256')!=binary_sha256 or certificate.get('hostname')!=host:
        raise ValueError('Native elasticity certificate host/binary/acceptance differs')
    expected=dict(IBRION=ibrion,ISIF=isif,NFREE=nfree,XC='PBE')
    if certificate.get('workflow')!=expected:raise ValueError('Native elasticity workflow differs')
    report_path=Path(certificate['calibration_report_file'])
    if not report_path.is_file() or sha(report_path)!=certificate['calibration_report_sha256']:
        raise ValueError('Native calibration evidence changed or is absent')
    report=json.loads(report_path.read_text());rows=report.get('results',[])
    if not rows or report.get('native_elastic_workflow_accepted') is not True:
        raise ValueError('Native calibration report does not prove acceptance')
    for row in rows:
        if row.get('native_tensor_comparison',{}).get('accepted') is not True:
            raise ValueError('Native reference tensor did not pass')
        xml=Path(row['native_quantum_output_dir'])/'vasprun.xml'
        if not xml.is_file() or sha(xml)!=row['XML_sha256']:raise ValueError('Native quantum evidence changed or is absent')
        outcar=xml.parent/'OUTCAR'
        if not outcar.is_file() or sha(outcar)!=row['native_OUTCAR_sha256']:
            raise ValueError('Native tensor evidence changed or is absent')
        if not np.allclose(read_native_tensor(outcar),row['Cij_GPa'],atol=1e-8,rtol=0):
            raise ValueError('Native tensor report differs from quantum output')
    return certificate
