"""Permit only the worker's recorded, byte-exact CRLF-to-LF transformation."""
import hashlib

def require_recorded_LF_input(name,frozen,executed,expected_source_sha256,encoding_report):
    sha=lambda data:hashlib.sha256(data).hexdigest()
    normalized=frozen.replace(b'\r\n',b'\n')
    if sha(frozen)!=expected_source_sha256:raise ValueError('Retained source differs from frozen manifest')
    if b'\r' in normalized or normalized.startswith(b'\xef\xbb\xbf'):raise ValueError('Unsupported source text control encoding')
    if normalized!=executed:raise ValueError('Executed numeric text differs beyond CRLF conversion')
    if encoding_report.get('conversion')!='CRLF_to_LF_only' or encoding_report.get('POTCAR_touched') is not False or encoding_report.get('numeric_text_and_geometry_unchanged') is not True:
        raise ValueError('Recorded conversion contract absent')
    expected=dict(source_sha256=sha(frozen),executed_sha256=sha(executed),CRLF_converted=frozen!=executed)
    if encoding_report.get('files',{}).get(name)!=expected:raise ValueError('Recorded source/executed hash binding differs')
    return expected
