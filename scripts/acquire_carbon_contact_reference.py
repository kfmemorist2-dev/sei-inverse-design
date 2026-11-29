"""Traceable explicit diamond product reference, without assuming equilibrium carbon."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import json
import urllib.request
import numpy as np
from pymatgen.core import Structure,Composition
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]


def main():
    out=ROOT/'inputs/contact_references_v1';out.mkdir(exist_ok=True)
    url='https://www.crystallography.net/cod/9008564.cif';path=out/'C_diamond_9008564.cif'
    if not path.exists():
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=30) as response:payload=response.read()
        if b'_cell_length_a' not in payload or b'9008564' not in payload:raise ValueError('Not the selected crystallographic record')
        path.write_bytes(payload)
    crystal=Structure.from_file(path)
    if not crystal.is_ordered or crystal.composition.reduced_composition!=Composition('C'):raise ValueError('Wrong carbon reference')
    if SpacegroupAnalyzer(crystal,symprec=.01).get_space_group_number()!=227:raise ValueError('Not the selected cubic diamond allotrope')
    if not np.allclose(crystal.lattice.abc,[3.56679]*3,atol=.0001,rtol=0):raise ValueError('Source cell differs')
    metadata=dict(phase_id='C_diamond',formula='C',source_url=url,cod_id='9008564',
        source_publication=dict(authors=['R. W. G. Wyckoff'],title='Crystal Structures, second edition',year=1963),
        source_spacegroup=227,source_ordered=True,source_CIF_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        retrieved_utc=datetime.now(timezone.utc).isoformat(),original_Nature_author_structure=False,
        scientific_role='Explicit carbon-product reference for Li2CO3 + 4Li -> 3Li2O + C(diamond)',
        interpretation='A negative converged reaction energy would witness one downhill route. A nonnegative value cannot establish stability against unenumerated products.',
        reference_boundary='No claim that diamond is the equilibrium carbon allotrope or the carbon morphology produced at the SEI. Graphite, carbide and other products remain outside this restricted test.',
        independent_DFT_energy_available=False,formation_energy_or_Li_stability_admitted=False)
    (out/'C_diamond_source.json').write_text(json.dumps(metadata,indent=2));print(json.dumps(metadata))


if __name__=='__main__':main()
