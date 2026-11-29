"""Lattice-resolution guards for explicit periodic vacancy-hop preparation."""
import itertools
import numpy as np

def shortest_translation(cell):
    cell=np.asarray(cell,float)
    if cell.shape!=(3,3) or not np.isfinite(cell).all():raise ValueError('Finite nonsingular cell required')
    smallest=float(np.linalg.svd(cell,compute_uv=False).min())
    if smallest<=1e-8:raise ValueError('Singular cell')
    upper=float(np.linalg.norm(cell,axis=1).min())
    # ||n A|| >= sigma_min(A)||n||. This bound contains every integer
    # candidate that could improve the shortest basis-vector upper bound.
    bound=int(np.ceil(upper/smallest));best=None
    if bound>30:raise ValueError('Reduce this ill-conditioned lattice before enumeration')
    for n in itertools.product(range(-bound,bound+1),repeat=3):
        if not any(n):continue
        length=float(np.linalg.norm(np.asarray(n)@cell))
        if best is None or length<best[0]:best=(length,list(n))
    return dict(length_A=best[0],integer_vector=best[1],enumeration_bound=bound)

def choose_diagonal_supercell(cell,max_hop_A,max_repeat=3):
    if not np.isfinite(max_hop_A) or max_hop_A<=0:raise ValueError('Positive finite hop length required')
    candidates=[]
    for scale in itertools.product(range(1,max_repeat+1),repeat=3):
        actual=np.diag(scale)@np.asarray(cell,float);shortest=shortest_translation(actual)
        if shortest['length_A']>2*max_hop_A+.001:
            candidates.append((int(np.prod(scale)),float(np.linalg.cond(actual)),scale,shortest))
    if not candidates:raise ValueError('No supercell resolves the requested image directions')
    size,_,scale,shortest=min(candidates)
    return dict(diagonal=list(scale),replication=size,shortest_translation=shortest,
        required_translation_A=2*max_hop_A+.001,
        scope='Minimum-image hop resolution only, not defect finite-size convergence')
