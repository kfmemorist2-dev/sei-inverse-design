"""Enumerate volume fractions and topology requests, never synthetic labels."""
from pathlib import Path
from fractions import Fraction
import itertools
import json

ROOT=Path(__file__).resolve().parents[1]

def simplex(parts,total):
    if parts==1:
        if total>0: yield (total,)
    else:
        for i in range(1,total-parts+2):
            for tail in simplex(parts-1,total-i): yield (i,)+tail

def main():
    phases=[x['phase_id'] for x in json.loads((ROOT/'data/phase_registry.json').read_text())]
    entries=[]
    for n in [1,2,3]:
        for combination in itertools.combinations(phases,n):
            for counts in simplex(n,10):
                fractions=[float(Fraction(c,10)) for c in counts]
                entries.append(dict(mixture_id=f'mix-{len(entries)+1:05d}',
                    phases=combination,volume_fractions=fractions,
                    fraction_basis='phase_volume_not_atom_or_mass_fraction',
                    composition_grid_step=.1,
                    topology_requests=['single_crystal','polycrystal'] if n==1 else
                         ['layered_all_distinct_orders','nanocrystal_voronoi','dispersed_in_continuous_matrix'],
                    boundary_conditions=['bulk_periodic','Li_contact_slab'],
                    layered_orders=list(itertools.permutations(combination)) if n>1 else [],
                    Li_contact_note='Li is a separate electrode boundary, not included in SEI volume fractions',
                    electronic_percolation_required=True,
                    split='Ag_holdout' if any('Ag' in p for p in combination) else 'development',
                    status='composition_request_not_atomistic_structure',
                    properties=None,training_allowed=False))
    counts={str(n):sum(len(x['phases'])==n for x in entries) for n in [1,2,3]}
    dest=ROOT/'data/mixture_requests_10pct.json'
    dest.write_text(json.dumps(dict(fraction_basis='volume',counts=counts,
        total=len(entries),requests=entries),ensure_ascii=False,indent=2),encoding='utf-8')
    print(counts,'total',len(entries))

if __name__=='__main__': main()
