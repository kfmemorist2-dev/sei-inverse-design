"""Freeze an auxiliary phosphate reduction-product reference, outside the eight seed phases."""
from pathlib import Path
import hashlib
import json
import math
import shutil
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints,Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'inputs/contact_references_v1'
    provenance=json.loads((source/'Li3P_source.json').read_text())
    cif=source/'Li3P_2007_structure.cif'
    if hashlib.sha256(cif.read_bytes()).hexdigest()!=provenance['source_CIF_sha256']:raise ValueError('Primary crystal source changed')
    s=Structure.from_file(cif).get_primitive_structure().get_sorted_structure()
    if len(s)!=8 or SpacegroupAnalyzer(s,symprec=.01).get_space_group_number()!=194:raise ValueError('Auxiliary reference symmetry differs')
    s=Structure(s.lattice,s.species,s.frac_coords)
    campaign=ROOT/'campaigns/contact_reference_DFT_v1';campaign.mkdir(exist_ok=False)
    folder=campaign/'Li3P';folder.mkdir();Poscar(s).write_file(folder/'POSCAR')
    shutil.copy2(cif,folder/'source.cif')
    common=dict(PREC='Accurate',EDIFF=1e-8,ENCUT=750,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,
        ADDGRID=True,LWAVE=False,LCHARG=False,ALGO='Normal',NELM=180,ISPIN=1,GGA='PE',ISYM=2,
        NCORE=1,NPAR=1,KPAR=1,NELECT=28)
    for name,cut,spacing in [('cut650',650,.30),('cut750',750,.30),('kfine750',750,.22),('cut850',850,.22),('kfine850',850,.16)]:
        leaf=folder/name;leaf.mkdir()
        Incar({**common,'ENCUT':cut,'IBRION':-1,'NSW':0,'ISIF':2}).write_file(leaf/'INCAR')
        Kpoints.gamma_automatic([max(1,math.ceil(v/spacing)) for v in s.lattice.reciprocal_lattice.abc]).write_file(leaf/'KPOINTS')
    Incar({**common,'IBRION':2,'ISIF':3,'NSW':200,'EDIFFG':-.003,'POTIM':.2}).write_file(folder/'INCAR.relax')
    entry=dict(phase='Li3P',input_atoms=8,paw_order=['Li_sv','P'],NELECT=28,charge_e=0,
        formula_units_in_input_cell=2,source_provenance=provenance,source_spacegroup_number=194,
        source_scope='DOI-linked COD copy of the 2007 author structure; not the original Nature interface input',
        role='auxiliary_Li_contact_product_reference',method='PBE_PAW54_scalar_relativistic_no_SOC',
        phase_directory='Li3P',convergence=dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01),
        source_coordinate_handling='Pymatgen symmetry-expands and idealizes rounded fractional thirds; original CIF retained unchanged.',
        status='prepared_not_evaluated',production_accepted=False)
    (folder/'provenance.json').write_text(json.dumps(entry,indent=2))
    (campaign/'manifest.json').write_text(json.dumps([entry],indent=2))
    for path in campaign.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    hashes={str(p.relative_to(campaign)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in campaign.rglob('*') if p.is_file()}
    (campaign/'input_hashes.json').write_text(json.dumps(hashes,indent=2))
    print('Prepared 8atom neutral Li3P auxiliary product reference; no energy, stability, or conductivity assigned')


if __name__=='__main__':main()
