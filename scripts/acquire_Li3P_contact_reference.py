"""Retrieve the author's Li3P CIF and primary thermodynamic-method reference."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import json
import urllib.request
import urllib.error
import subprocess
import shutil
import numpy as np
from pymatgen.core import Structure,Composition
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]


def download(url):
    request=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 (scientific-reproducibility)'})
    with urllib.request.urlopen(request,timeout=45) as response:return response.read(),response.url


def main():
    out=ROOT/'inputs/contact_references_v1';out.mkdir(exist_ok=True)
    cif=out/'Li3P_2007_structure.cif'
    url='https://journals.iucr.org/e/issues/2007/04/00/br2030/br2030sup1.cif'
    retrieval_note='Publisher CIF'
    if not cif.exists():
        try:payload,actual=download(url)
        except urllib.error.HTTPError as exc:
            if exc.code!=403:raise
            query='https://www.crystallography.net/cod/result?doi=10.1107%2FS1600536807008422&format=json'
            response,_=download(query);records=json.loads(response)
            selected=next(r for r in records if r['file']=='2212780' and r['doi']=='10.1107/S1600536807008422')
            (out/'Li3P_COD_DOI_query.json').write_bytes(response)
            payload,actual=download('https://www.crystallography.net/cod/'+selected['file']+'.cif')
            retrieval_note='Publisher direct CIF HTTP403; COD2212780 copy linked to the same primary publication DOI'
        if b'_cell_length_a' not in payload or b'_atom_site_fract_z' not in payload:raise ValueError('Publisher did not return a crystallographic CIF')
        if b'10.1107/S1600536807008422' not in payload:raise ValueError('CIF does not identify the primary publication')
        cif.write_bytes(payload)
    else:
        previous=json.loads((out/'Li3P_source.json').read_text()) if (out/'Li3P_source.json').exists() else {}
        actual=previous.get('structure_source_url','https://www.crystallography.net/cod/2212780.cif')
        retrieval_note=previous.get('structure_retrieval_note','Existing DOI-linked CIF retained')
    crystal=Structure.from_file(cif)
    if not crystal.is_ordered or crystal.composition.reduced_composition!=Composition('Li3P'):raise ValueError('Wrong or partial Li3P composition')
    group=SpacegroupAnalyzer(crystal,symprec=.01).get_space_group_number()
    if group!=194 or len(crystal)!=8:raise ValueError('Wrong author Li3P structure')
    if not np.allclose(crystal.lattice.abc,[4.2286,4.2286,7.5566],atol=.0002,rtol=0):raise ValueError('Publisher lattice differs from article table')
    references=ROOT/'references/Li_contact_methods';references.mkdir(exist_ok=True)
    paper=references/'Zhu_He_Mo_2015_stability.pdf'
    method_url='https://terpconnect.umd.edu/~yfmo/Mo-SE%20stability-ACS%20ami2015.pdf'
    if not paper.exists():
        try:data,_=download(method_url)
        except urllib.error.URLError:
            # Windows Schannel uses the system certificate chain and can
            # recover a missing intermediate without disabling verification.
            curl=shutil.which('curl.exe') or shutil.which('curl')
            if not curl:raise
            partial=paper.with_suffix('.pdf.part')
            subprocess.run([curl,'--fail','--location','--silent','--show-error','--max-time','45',
                method_url,'--output',str(partial)],check=True)
            data=partial.read_bytes();partial.unlink()
        if not data.startswith(b'%PDF'):raise ValueError('Author repository did not return the method PDF')
        paper.write_bytes(data)
    metadata=dict(retrieved_utc=datetime.now(timezone.utc).isoformat(),structure_source_url=actual,
        publisher_direct_CIF_url=url,structure_retrieval_note=retrieval_note,
        structure_doi='10.1107/S1600536807008422',authors=['Y. Dong','F. J. DiSalvo'],
        article='Reinvestigation of trilithium phosphide, Li3P',year=2007,
        source_temperature_K=167,source_spacegroup=group,source_atoms=len(crystal),source_ordered=crystal.is_ordered,
        source_lattice_abc_A=list(crystal.lattice.abc),source_CIF_sha256=hashlib.sha256(cif.read_bytes()).hexdigest(),
        experimental_structure_only=True,original_Nature_author_structure=False,
        scientific_role='Auxiliary product reference for independent Li3PO4 + 8Li -> Li3P + 4Li2O reaction energy; not an extra seed counted as completed.',
        method_doi='10.1021/acsami.5b07517',method_author_repository_url=method_url,
        method_pdf_sha256=hashlib.sha256(paper.read_bytes()).hexdigest(),
        independent_DFT_energy_available=False,formation_energy_or_Li_stability_admitted=False,
        method_boundary='Use the grand-potential/reaction-energy definition, with new consistent raw PBE/PAW54 labels. Do not mix MP corrected energies into our raw PBE pool.')
    (out/'Li3P_source.json').write_text(json.dumps(metadata,indent=2));print(json.dumps(metadata))


if __name__=='__main__':main()
