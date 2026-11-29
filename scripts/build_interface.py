"""Build geometric interface candidates from two externally verified CIFs.

This is a pymatgen geometry baseline, not an InterOptimus ground-state search.
"""
import argparse
import hashlib
import json
from pathlib import Path
from pymatgen.core import Structure
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--substrate', type=Path, required=True)
    p.add_argument('--film', type=Path, required=True)
    p.add_argument('--substrate-hkl', type=int, nargs=3, required=True)
    p.add_argument('--film-hkl', type=int, nargs=3, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--max-area', type=float, default=150)
    p.add_argument('--max-candidates', type=int, default=20)
    p.add_argument('--length-tolerance', type=float, default=.03)
    p.add_argument('--angle-tolerance', type=float, default=.01)
    args = p.parse_args()
    if args.max_candidates < 1 or args.max_area <= 0:
        p.error('Positive candidate and area limits required')
    if not any(args.substrate_hkl) or not any(args.film_hkl):
        p.error('Miller index must not be zero')
    a,b = Structure.from_file(args.substrate),Structure.from_file(args.film)
    if not a.is_ordered or not b.is_ordered:
        p.error('Resolve partial occupancies before constructing interfaces')
    builder = CoherentInterfaceBuilder(substrate_structure=a,film_structure=b,
        film_miller=tuple(args.film_hkl), substrate_miller=tuple(args.substrate_hkl),
        label_index=True, zslgen=ZSLGenerator(max_area=args.max_area,
            max_length_tol=args.length_tolerance, max_angle_tol=args.angle_tolerance))
    args.output.mkdir(parents=True,exist_ok=True)
    records = []
    if not builder.zsl_matches:
        (args.output/'manifest.json').write_text(json.dumps(dict(status='no_lattice_match',
            settings=vars(args),candidates=[]),default=str,indent=2),encoding='utf-8')
        print('No lattice match within specified search limits')
        return
    for termination in builder.terminations:
        for s in builder.get_interfaces(termination=termination, gap=2.0,
                vacuum_over_film=15,film_thickness=10,substrate_thickness=10,in_layers=False):
            if len(records) >= args.max_candidates: break
            name=f'candidate-{len(records)+1:04d}.cif'
            s.to(filename=str(args.output/name))
            records.append(dict(file=name,termination=list(termination),sites=len(s),
                minimum_periodic_distance_A=float(min(s.distance_matrix[i,j]
                    for i in range(len(s)) for j in range(i))),
                status='geometry_only_requires_collision_charge_and_energy_validation'))
        if len(records) >= args.max_candidates: break
    manifest=dict(inputs={str(f.resolve()):hashlib.sha256(f.read_bytes()).hexdigest()
                         for f in [args.substrate,args.film]},
        settings=vars(args),candidates=records,
        caveats=['No ground-state search','No DFT labels','No fixed-layer constraints applied',
                 '2 A gap is an initial search setting, not a verified equilibrium distance',
                 'Miller indices refer to the supplied cells; no automatic cell standardization'])
    (args.output/'manifest.json').write_text(json.dumps(manifest,default=str,indent=2),encoding='utf-8')
    print(f'Built {len(records)} geometric candidates')

if __name__ == '__main__': main()
