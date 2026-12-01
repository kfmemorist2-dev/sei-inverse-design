"""Resolve sub-eight-decimal XML EDIFF display using the actual OUTCAR criterion."""
import math,re

def require_actual_ediff(outcar,expected,xml_display):
    if not math.isfinite(expected) or expected<=0:raise ValueError('Positive finite EDIFF required')
    text=outcar.decode(errors='replace') if isinstance(outcar,bytes) else outcar
    values=re.findall(r'\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM',text)
    if len(values)!=1 or float(values[0])!=expected:raise ValueError('Actual runtime OUTCAR EDIFF differs')
    if float(xml_display)!=float(format(expected,'.8f')):raise ValueError('XML EDIFF differs beyond its eight-decimal display precision')
    return dict(actual_EDIFF_from_runtime_OUTCAR=expected,XML_EDIFF_display_value=float(xml_display),
                XML_EDIFF_eight_decimal_format_verified=True)
