"""Traceable gamma phosphate and explicitly idealized beta nitride references."""
from pathlib import Path
import hashlib
import itertools
import json
import math
import numpy as np
from pymatgen.core import Structure,Lattice
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]
PAW={'Li':'Li_sv','N':'N','P':'P','O':'O'}

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    reconstruction=ROOT/'inputs/reconstructed_beta_Li3N_v1';reconstruction.mkdir(exist_ok=False)
    pdf=ROOT/'references/polymorph_methods/beta_Li3N_2024_SI.pdf'
    coordinates=[[0,0,.25],[1/3,2/3,.58742],[1/3,2/3,.25]]
    lattice=Lattice.hexagonal(3.57369,6.36206)
    average=Structure.from_spacegroup(194,lattice,[{'Li':1.0},{'Li':.919},{'N':.946}],coordinates)
    average.to(filename=str(reconstruction/'experimental_average_partial_occupancy.cif'))
    ideal=Structure.from_spacegroup(194,lattice,['Li','Li','N'],coordinates).get_sorted_structure()
    ideal.to(filename=str(reconstruction/'ideal_full_occupancy.cif'))
    if len(ideal)!=8 or ideal.composition.reduced_formula!='Li3N' or SpacegroupAnalyzer(ideal,symprec=.001).get_space_group_number()!=194:
        raise ValueError('Reconstructed ideal beta nitride failed structure checks')
    source=dict(doi='10.1038/s41565-024-01813-z',source_locator='SI Supplementary Tables 5 and 6, PDF pages 9 and 10',
        source_PDF_sha256=sha(pdf),lattice_a_A=3.57369,lattice_c_A=6.36206,asymmetric_unit_coordinates=coordinates,
        source_site_occupancies=[1.0,.919,.946],source_site_labels=['Li_2b','Li_4f','N_2c'],
        idealization='All occupancies explicitly filled to one for a stoichiometric reference; not the measured vacancy-rich crystal',
        experimental_average_is_disordered_and_not_direct_DFT_input=True,
        ideal_CIF_sha256=sha(reconstruction/'ideal_full_occupancy.cif'),
        average_CIF_sha256=sha(reconstruction/'experimental_average_partial_occupancy.cif'))
    (reconstruction/'provenance.json').write_text(json.dumps(source,indent=2))
    # A neutral Schottky quartet gives 5.56% Li/N vacancies in this 3x3x1
    # computational supercell; configurations are candidates, not refined data.
    defect_dir=reconstruction/'neutral_defect_candidates';defect_dir.mkdir()
    parent=ideal.copy();parent.make_supercell([3,3,1])
    nitrogen=[i for i,s in enumerate(parent) if s.specie.symbol=='N'][0]
    li4f=[i for i,s in enumerate(parent) if s.specie.symbol=='Li' and not any(abs((s.frac_coords[2]-z+.5)%1-.5)<1e-5 for z in [.25,.75])]
    ranked=sorted(itertools.combinations(li4f,3),key=lambda ids:sum(parent.get_distance(nitrogen,i) for i in ids))
    chosen=[ranked[0],ranked[len(ranked)//2],ranked[-1]]
    defect_records=[]
    for name,indices in zip(['clustered','intermediate','dispersed'],chosen):
        s=parent.copy();s.remove_sites([nitrogen,*indices]);path=defect_dir/(name+'.cif');s.to(filename=str(path))
        if len(s)!=68 or s.composition['Li']!=51 or s.composition['N']!=17:raise ValueError('Neutral defect stoichiometry mismatch')
        defect_records.append(dict(case=name,source_CIF_sha256=sha(path),atoms=len(s),formal_ionic_charge_e=0,
            neutral_PAW_NELECT=238,parent_supercell=[3,3,1],removed_N_site=nitrogen,removed_Li_4f_sites=indices,
            Li_vacancy_fraction=3/54,N_vacancy_fraction=1/18,Li_4f_occupancy=33/36,N_2c_occupancy=17/18,
            geometry_only=True,DFT_job_submitted=False,formation_energy_eV=None,ionic_conductivity_S_cm=None,
            limitation='One vacancy arrangement per deterministic distance class; size and configurational convergence pending'))
    (defect_dir/'manifest.json').write_text(json.dumps(defect_records,indent=2))
    dest=ROOT/'campaigns/polymorph_GPU_v1';dest.mkdir(exist_ok=False);records=[]
    for phase,path,sg,provenance in [
        ('beta_Li3N_ideal',reconstruction/'ideal_full_occupancy.cif',194,source),
        ('gamma_Li3PO4',ROOT/'inputs/cod/polymorphs/9011924.cif',62,
         json.loads((ROOT/'inputs/cod/polymorphs/gamma_Li3PO4_metadata.json').read_text()))]:
        s=Structure.from_file(path).get_primitive_structure().get_sorted_structure()
        if SpacegroupAnalyzer(s,symprec=.01).get_space_group_number()!=sg:raise ValueError('Input polymorph symmetry mismatch')
        folder=dest/phase;folder.mkdir();Poscar(s).write_file(folder/'POSCAR')
        common=dict(PREC='Accurate',EDIFF=1e-7,ENCUT=750,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,
            ADDGRID=True,LWAVE=False,LCHARG=False,ALGO='Normal',NELM=160,ISPIN=1,GGA='PE',ISYM=2,NCORE=1)
        for name,cut,spacing in [('cut650',650,.30),('cut750',750,.30),('kfine750',750,.22),('cut850',850,.22),('kfine850',850,.16)]:
            sd=folder/name;sd.mkdir();Incar({**common,'ENCUT':cut,'IBRION':-1,'NSW':0,'ISIF':2}).write_file(sd/'INCAR')
            Kpoints.gamma_automatic([max(1,math.ceil(v/spacing)) for v in s.lattice.reciprocal_lattice.abc]).write_file(sd/'KPOINTS')
        Incar({**common,'IBRION':2,'ISIF':3,'NSW':160,'EDIFFG':-.01,'POTIM':.3}).write_file(folder/'INCAR.relax')
        Incar({**common,'IBRION':6,'ISIF':3,'NSW':1,'NFREE':2,'POTIM':.015,'EDIFF':1e-8}).write_file(folder/'INCAR.elastic')
        row=dict(phase=phase,input_atoms=len(s),paw_order=[PAW[x] for x in Poscar(s).site_symbols],
            source_sha256=sha(path),source_file=str(path.relative_to(ROOT)),source_spacegroup_number=sg,source_provenance=provenance,
            method='PBE_PAW54_scalar_relativistic_no_SOC',role='SEI_polymorph_seed',
            source_scope='Related-literature or COD seed, not the original Nature atomistic input',
            convergence=dict(energy_eV_atom=.001,stress_GPa=.05),phase_directory=phase,status='prepared_GPU_DFT_pending')
        (folder/'provenance.json').write_text(json.dumps(row,indent=2));records.append(row)
    (dest/'manifest.json').write_text(json.dumps(records,indent=2))
    print('Prepared two polymorphs and three neutral 68-atom vacancy arrangements; no property labels created')


if __name__=='__main__':main()
