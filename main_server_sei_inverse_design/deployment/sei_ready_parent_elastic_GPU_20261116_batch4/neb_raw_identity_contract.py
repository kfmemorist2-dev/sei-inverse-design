"""Identity checks on actual VASP XML, independent of worker provenance claims."""
import xml.etree.ElementTree as ET


def paw_signature(xml_bytes):
    root = ET.fromstring(xml_bytes)
    array = root.find("atominfo/array[@name='atomtypes']")
    if array is None:
        raise ValueError('Actual XML atomtypes absent')
    fields = [item.text.strip() for item in array.findall('field')]
    required = ['atomspertype', 'element', 'valence', 'pseudopotential']
    if not set(required).issubset(fields):
        raise ValueError('Actual XML PAW identity fields absent')
    signature = []
    for row in array.findall('set/rc'):
        values = {key: item.text.strip() for key, item in zip(fields, row.findall('c'))}
        if not set(required).issubset(values):
            raise ValueError('Incomplete actual PAW row')
        title = values['pseudopotential']
        tokens = title.split()
        if len(tokens) < 3 or tokens[1].split('_')[0] != values['element']:
            raise ValueError('Actual PAW slot/element mismatch')
        signature.append(dict(atomspertype=int(values['atomspertype']),
                              element=values['element'], valence=float(values['valence']),
                              pseudopotential=title))
    if not signature:
        raise ValueError('Actual PAW rows absent')
    return signature


def require_same_paw(xml_bytes, expected):
    actual = paw_signature(xml_bytes)
    if actual != expected:
        raise ValueError('Actual XML PAW identity/composition differs from endpoints')
    return actual


def require_normal_gpu_termination(outcar, stdout):
    if b'General timing and accounting' not in outcar:
        raise ValueError('Normal VASP termination absent')
    if b'OpenACC runtime initialized' not in stdout:
        raise ValueError('Actual GPU runtime absent')
