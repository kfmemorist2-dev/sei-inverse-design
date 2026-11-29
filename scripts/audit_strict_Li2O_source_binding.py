"""Bind the new Li2O path to its actual strict neutral parent and endpoints.

This is an input/source audit. It does not evaluate the running NEB or assign
an activation energy, stability, size convergence, or conductivity.
"""
from pathlib import Path
import hashlib
import io
import json
import zipfile
from collections import Counter
import numpy as np
from ase.io import read
from ase.geometry import find_mic

ROOT = Path(__file__).resolve().parents[1]


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def audit(root=ROOT):
    package = root / 'deployment/Li2O_strict_parent_NEB_P40_v1'
    manifest_bytes = (package / 'manifest.json').read_bytes()
    manifest = json.loads(manifest_bytes)
    meta = manifest['metadata']
    receipt = json.loads((root / 'results/Li2O_strict_parent_NEB_submission.json').read_bytes())
    if sha(manifest_bytes) != receipt['package_manifest_sha256']:
        raise ValueError('Submitted NEB package identity differs')
    for name, digest in manifest['files'].items():
        if sha((package / name).read_bytes()) != digest:
            raise ValueError('Frozen NEB package file differs: ' + name)
    parent_bytes = (root / meta['strict_neutral_parent_audit']).read_bytes()
    if sha(parent_bytes) != meta['strict_neutral_parent_audit_sha256']:
        raise ValueError('Strict neutral parent audit differs')
    parent_audit = json.loads(parent_bytes)
    if not parent_audit['strict_parent_geometry_passed'] or not parent_audit['raw_native_tensor_audit_passed']:
        raise ValueError('Strict neutral parent was not accepted')
    source = meta['parent_archive']
    payload = (root / 'results/server_bundles' / source['file']).read_bytes()
    if len(payload) != source['bytes'] or sha(payload) != source['sha256']:
        raise ValueError('Actual neutral parent archive differs')
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        candidates = [n for n in z.namelist() if n.endswith('/CONTCAR')
                      and sha(z.read(n)) == meta['parent_CONTCAR_sha256']]
        if not candidates:
            raise ValueError('Exact neutral parent CONTCAR missing')
        parent = read(io.StringIO(z.read(candidates[0]).decode()), format='vasp')
    if parent_audit['parent_CONTCAR_sha256'] != meta['parent_CONTCAR_sha256']:
        raise ValueError('Neutral audit and path use different parents')
    perfect = read(root / 'deployment/Li2O_strict_parent_endpoints_v1/perfect_reference_POSCAR', format='vasp')
    repeated = parent.repeat(meta['supercell'])
    if Counter(perfect.get_chemical_symbols()) != Counter(repeated.get_chemical_symbols()):
        raise ValueError('Perfect reference composition differs from strict parent supercell')
    if repeated.get_chemical_symbols() != perfect.get_chemical_symbols():
        # POSCAR groups repeated supercells by element. Compare actual sites
        # independently of that harmless reordering.
        repeated = repeated[np.argsort(repeated.numbers, kind='stable')]
    if not np.allclose(perfect.cell.array, repeated.cell.array, atol=1e-7, rtol=0):
        raise ValueError('Perfect reference cell differs from strict parent supercell')
    for element in set(perfect.get_chemical_symbols()):
        a = perfect.positions[np.array(perfect.get_chemical_symbols()) == element]
        b = repeated.positions[np.array(repeated.get_chemical_symbols()) == element]
        from scipy.optimize import linear_sum_assignment
        _, distances = find_mic((a[:, None] - b[None, :]).reshape(-1, 3), perfect.cell, pbc=True)
        matrix = distances.reshape(len(a), len(b))
        rows, columns = linear_sum_assignment(matrix)
        if matrix[rows, columns].max() > 1e-6:
            raise ValueError('Perfect reference sites differ from strict parent')
    endpoints = []
    for label, vacancy in [('initial', 0), ('final', 14)]:
        bound = receipt['paired_audit']['endpoints'][label]
        raw_audit = (root / bound['source_audit']).read_bytes()
        if sha(raw_audit) != bound['source_audit_sha256']:
            raise ValueError('Source endpoint audit differs')
        source_audit = json.loads(raw_audit)
        xml = (package / label / 'vasprun.xml').read_bytes()
        if sha(xml) != bound['XML_sha256'] or sha(xml) != source_audit['XML_sha256']:
            raise ValueError('Endpoint actual XML binding differs')
        if sha((package / label / 'CONTCAR').read_bytes()) != bound['CONTCAR_sha256']:
            raise ValueError('Endpoint CONTCAR binding differs')
        actual = read(package / label / 'vasprun.xml', format='vasp-xml')
        force = float(np.linalg.norm(actual.get_forces(), axis=1).max())
        if not np.isfinite(force) or force > .005 or abs(force - source_audit['max_force_eV_A']) > 1e-10:
            raise ValueError('Strict endpoint force gate failed')
        if source_audit['actual_vacancy_audit']['vacancy_site_in_pristine'] != vacancy:
            raise ValueError('Endpoint vacancy identity differs')
        if source_audit['perfect_reference_sha256'] != sha((root / 'deployment/Li2O_strict_parent_endpoints_v1/perfect_reference_POSCAR').read_bytes()):
            raise ValueError('Endpoint classification used a different perfect reference')
        if not np.allclose(actual.cell.array, perfect.cell.array, atol=1e-7, rtol=0):
            raise ValueError('Endpoint fixed cell differs from strict neutral parent')
        endpoints.append(dict(endpoint=label,XML_sha256=sha(xml),max_force_eV_A=force,
                              source_audit=bound['source_audit'],vacancy_site=vacancy))
    return dict(source_binding_passed=True,package_manifest_sha256=sha(manifest_bytes),
                parent_CONTCAR_sha256=meta['parent_CONTCAR_sha256'],
                actual_neutral_supercell_sites_verified=True,endpoints=endpoints,
                endpoint_force_threshold_eV_A=.005,NEB_results_evaluated=False,
                legacy_parent_barrier_transferred=False,production_transport_admitted=False)


if __name__ == '__main__':
    result = audit()
    out = ROOT / 'results/Li2O_strict_parent_source_binding_audit.json'
    out.write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf-8')
    print(json.dumps(result))
