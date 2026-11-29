"""Prepare reproducible PBE bulk pilots from provenance-tracked COD crystals."""
from pathlib import Path
import hashlib
import json
import math
import argparse
from pymatgen.core import Structure, Composition
from pymatgen.io.vasp import Poscar, Incar, Kpoints
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]
SELECTED={'LiF':'9008667','Li2S':'9009060','AgF':'9008598','Ag2S':'9011414'}
PAW={'Li':'Li_sv','F':'F','S':'S','Ag':'Ag'}
EXTENDED={'Li2O':'9009059','Li3N':'1544904','Li2CO3':'9008283',
          'Li3PO4':'9012500','Li':'9008542','Ag':'9008459'}
EXPECTED_SG={'LiF':225,'Li2S':225,'AgF':225,'Ag2S':14,
             'Li2O':225,'Li3N':191,'Li2CO3':15,'Li3PO4':31,'Li':229,'Ag':225}
PAW.update(O='O',N='N',P='P',C='C')

def main():
    p=argparse.ArgumentParser(); p.add_argument('--extend',action='store_true')
    args=p.parse_args()
    selected={**SELECTED,**EXTENDED} if args.extend else SELECTED
    dest=ROOT/'campaigns/bulk_pilot_v1'; dest.mkdir(parents=True,exist_ok=True)
    manifest=[]
    for phase,cod in selected.items():
        source=ROOT/f'inputs/cod/{cod}.cif'
        s=Structure.from_file(source)
        assert s.is_ordered and s.composition.reduced_composition==Composition(phase).reduced_composition
        assert SpacegroupAnalyzer(s,symprec=.01).get_space_group_number()==EXPECTED_SG[phase]
        original=s
        s=s.get_primitive_structure().get_sorted_structure()
        s=Structure(s.lattice,s.species,s.frac_coords)
        d=dest/phase; d.mkdir(exist_ok=True)
        Poscar(s).write_file(d/'POSCAR')
        s.to(filename=str(d/'input.cif'))
        common=dict(PREC='Accurate',EDIFF=1e-7,ENCUT=750,ISMEAR=0,SIGMA=.05,
                    LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                    ALGO='Normal',NELM=160,ISPIN=1,GGA='PE',ISYM=2)
        # Engineering choice: tighter than the paper; no SOC in this pilot.
        stages=[('cut650',650,.30),('cut750',750,.30),('kfine750',750,.22),
                ('cut850',850,.22),('kfine850',850,.16)]
        for name,cut,spacing in stages:
            sd=d/name; sd.mkdir(exist_ok=True)
            mesh=[max(1,math.ceil(v/spacing)) for v in s.lattice.reciprocal_lattice.abc]
            Incar({**common,'ENCUT':cut,'IBRION':-1,'NSW':0,'ISIF':2}).write_file(sd/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(sd/'KPOINTS')
        Incar({**common,'IBRION':2,'ISIF':3,'NSW':160,'EDIFFG':-.01,
               'POTIM':.3}).write_file(d/'INCAR.relax')
        Incar({**common,'IBRION':6,'ISIF':3,'NSW':1,'NFREE':2,
               'POTIM':.015,'EDIFF':1e-8}).write_file(d/'INCAR.elastic')
        entry=dict(phase=phase,cod_id=cod,source_url=f'https://www.crystallography.net/cod/{cod}.cif',
             source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
             source_formula=original.composition.reduced_formula,
             source_spacegroup_number=SpacegroupAnalyzer(original,symprec=.01).get_space_group_number(),
             input_atoms=len(s),input_volume_A3=s.volume,
             species_order=Poscar(s).site_symbols,
             paw_order=[PAW[x] for x in Poscar(s).site_symbols],
             phase_directory=phase,method='PBE_PAW54_scalar_relativistic_no_SOC',
             role='metal_reference' if phase in ['Li','Ag'] else 'SEI_phase_seed',
             polymorph_note='alpha_Li3N_P6mmm_not_the_P63mmc_Table2_entry' if phase=='Li3N' else None,
             convergence=dict(energy_eV_atom=.001,stress_GPa=.05),
             source_scope='experimental_seed_not_original_Nature_calculation_structure',
             status='prepared_not_evaluated')
        (d/'provenance.json').write_text(json.dumps(entry,indent=2),encoding='utf-8')
        manifest.append(entry)
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    registry=json.loads((ROOT/'data/phase_registry.json').read_text())
    for x in registry:
        if x['phase_id'] in selected:
            x.update(structure_path=f'campaigns/bulk_pilot_v1/{x["phase_id"]}/input.cif',
                 polymorph_status='COD_formula_ordering_spacegroup_checked',
                 status='experimental_seed_prepared_DFT_pending')
    (ROOT/'data/phase_registry.json').write_text(json.dumps(registry,indent=2),encoding='utf-8')
    print('Prepared',len(manifest),'experimental bulk seeds')

if __name__=='__main__': main()
