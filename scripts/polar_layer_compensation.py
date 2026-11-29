"""Explicit atom-conserving candidate reconstructions of alternating charged planes.

This is ionic geometry, not electronic-polarization or surface-energy prediction.
"""
import itertools
import math
import numpy as np
OXI={'Li':1,'Ag':1,'F':-1,'S':-2}

def component_layers(structure,label,tolerance=1e-4):
    normal=np.cross(*structure.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
    selected=[i for i,x in enumerate(structure.site_properties['interface_label']) if x==label]
    if not selected:raise ValueError('Missing component')
    ordered=sorted(selected,key=lambda i:structure[i].coords@normal);layers=[]
    for i in ordered:
        z=float(structure[i].coords@normal)
        if not layers or abs(z-layers[-1]['z_A'])>tolerance:layers.append(dict(z_A=z,indices=[]))
        layers[-1]['indices'].append(i)
    for layer in layers:layer['formal_charge_e']=sum(OXI[structure[i].specie.symbol] for i in layer['indices'])
    q=layers[0]['formal_charge_e'];spacing=np.diff([r['z_A'] for r in layers])
    if len(layers)<2 or len(layers)%2 or q<=0 or any(r['formal_charge_e']!=q*(-1)**i for i,r in enumerate(layers)):
        raise ValueError('Requires even alternating equal-magnitude planes, positive bottom and negative top')
    if not np.allclose(spacing,spacing[0],atol=tolerance,rtol=0):raise ValueError('Nonuniform planes require a separate compensation derivation')
    return dict(normal=normal,indices=selected,layers=layers,plane_charge_e=q,spacing_A=float(spacing[0]),
        formal_dipole_eA=float(sum(OXI[structure[i].specie.symbol]*(structure[i].coords@normal) for i in selected)))

def selected_patterns(structure,component,kind,limit=3):
    layer=component['layers'][0 if kind=='cation' else -1]
    candidates=[i for i in layer['indices'] if (OXI[structure[i].specie.symbol]>0)==(kind=='cation')]
    charges={abs(OXI[structure[i].specie.symbol]) for i in candidates}
    if len(charges)!=1:raise ValueError('Mixed-valence movable plane requires review')
    valence=next(iter(charges));number=component['plane_charge_e']/(2*valence)
    if abs(number-round(number))>1e-10 or not 0<number<=len(candidates):raise ValueError('No integer half-plane-charge relocation')
    number=int(round(number));dist=structure.distance_matrix
    if math.comb(len(candidates),number)<=2000:
        choices=list(itertools.combinations(candidates,number));method='all_patterns_ranked_by_lateral_minimum_spacing'
    else:
        choices=set()
        for seed in candidates:
            chosen=[seed]
            while len(chosen)<number:
                rest=[i for i in candidates if i not in chosen]
                chosen.append(max(rest,key=lambda i:(min(dist[i,j] for j in chosen),-i)))
            choices.add(tuple(sorted(chosen)))
        choices=sorted(choices);method='bounded_farthest_point_seed_search_not_exhaustive'
    def score(choice):return min((dist[i,j] for i,j in itertools.combinations(choice,2)),default=float('inf'))
    selected=sorted(choices,key=lambda choice:(-score(choice),choice))[:limit]
    return [dict(indices=list(c),moved_charge_magnitude_e=number*valence,pattern_search=method,
        minimum_moved_ion_spacing_A=None if number==1 else float(score(c)),patterns_considered=len(choices)) for c in selected]

def compensated_coordinates(structure,components,schemes,patterns):
    cart=structure.cart_coords.copy();normal=components['substrate']['normal'];moves=[]
    if not np.allclose(normal,components['film']['normal'],atol=1e-9,rtol=0):raise ValueError('Different component normals')
    sub_d=components['substrate']['spacing_A'];film_d=components['film']['spacing_A']
    for label in ['substrate','film']:
        component=components[label];kind=schemes[label];pattern=patterns[label]
        dz=len(component['layers'])*component['spacing_A']*(1 if kind=='cation' else -1)
        expected=component['plane_charge_e']/2
        if abs(sum(OXI[structure[i].specie.symbol] for i in pattern['indices']))!=expected:raise ValueError('Relocated formal charge differs')
        for i in pattern['indices']:
            cart[i]+=dz*normal;moves.append(dict(atom=i,species=structure[i].specie.symbol,component=label,reconstruction_normal_displacement_A=dz))
        lower_extension=component['spacing_A'] if kind=='anion' else 0.
        rigid_shift=lower_extension+(sub_d if label=='film' else 0.)
        cart[component['indices']]+=rigid_shift*normal
        dipole=sum(OXI[structure[i].specie.symbol]*(cart[i]@normal) for i in component['indices'])
        if abs(dipole)>1e-7:raise ValueError('Component geometric dipole not cancelled')
    cell=structure.lattice.matrix.copy();cell[2]+=(sub_d+film_d)*normal
    return cart,cell,moves
