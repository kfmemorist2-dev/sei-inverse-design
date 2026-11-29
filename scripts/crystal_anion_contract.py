"""Composition alone does not identify a molecular anion in a crystal."""
from pymatgen.core import Composition


def screen_oxalate_motif(structure):
    if structure.composition.element_composition.reduced_composition!=Composition('Li2C2O4').reduced_composition:
        return dict(applicable=False)
    if not structure.is_ordered:return dict(applicable=True,geometric_motif_passed=False,reason='partial_occupancy_requires_separate_review')
    carbons=[i for i,s in enumerate(structure) if s.specie.symbol=='C'];oxygens=[i for i,s in enumerate(structure) if s.specie.symbol=='O']
    cc=[[float(n.nn_distance) for n in structure.get_neighbors(structure[i],1.8) if n.specie.symbol=='C'] for i in carbons]
    co=[[float(n.nn_distance) for n in structure.get_neighbors(structure[i],1.7) if n.specie.symbol=='O'] for i in carbons]
    oc=[[float(n.nn_distance) for n in structure.get_neighbors(structure[i],1.7) if n.specie.symbol=='C'] for i in oxygens]
    passed=bool(carbons and len(carbons)%2==0 and all(len(x)==1 and x[0]>=1.2 for x in cc) and all(len(x)==2 and min(x)>=1.1 for x in co) and all(len(x)==1 for x in oc))
    return dict(applicable=True,geometric_motif_passed=passed,C_C_degree=[len(x) for x in cc],C_O_degree=[len(x) for x in co],O_C_degree=[len(x) for x in oc],
                C_C_lengths_A=cc,C_O_lengths_A=co,cutoffs_A=dict(C_C=[1.2,1.8],C_O=[1.1,1.7]),
                scope='Periodic local covalent-geometry screen for isolated C2O4 dimers; no oxidation state, thermodynamic stability or project DFT label assigned')
