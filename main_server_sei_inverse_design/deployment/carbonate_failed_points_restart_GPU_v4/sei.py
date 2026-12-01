"""Auditable numerical primitives; units are part of the public interface."""
import numpy as np


def cauchy_to_second_piola(stress, deformation):
    """Pull back Cauchy stress: S=det(F) F^-1 sigma F^-T (same units).

    Reference: https://solidmechanics.org/Text/Chapter3_5/Chapter3_5.htm
    Needed before inferring material-tangent symmetry at a prestressed cell.
    """
    sigma=np.asarray(stress,float);f=np.asarray(deformation,float)
    if sigma.shape!=(3,3) or f.shape!=(3,3) or not np.isfinite(sigma).all() or not np.isfinite(f).all():
        raise ValueError('Finite 3x3 stress and deformation required')
    jac=float(np.linalg.det(f))
    if jac<=0:raise ValueError('Deformation must preserve orientation')
    inverse=np.linalg.inv(f)
    return jac*inverse@sigma@inverse.T


def vrh(c_gpa):
    """Voigt-Reuss-Hill moduli, engineering Voigt order xx yy zz yz xz xy.

    Positive definiteness is a zero-stress elastic check, not phase stability.
    """
    c = np.asarray(c_gpa, dtype=float)
    if c.shape != (6, 6) or not np.isfinite(c).all():
        raise ValueError('Expected a finite 6x6 stiffness matrix in GPa')
    if not np.allclose(c, c.T, atol=1e-6, rtol=1e-6):
        raise ValueError('Stiffness matrix is not symmetric')
    c = (c + c.T) / 2
    eigenvalues = np.linalg.eigvalsh(c)
    if eigenvalues.min() <= 0:
        raise ValueError('Elastic matrix is not positive definite')
    s = np.linalg.inv(c)
    diag = lambda a: a[0, 0] + a[1, 1] + a[2, 2]
    off = lambda a: a[0, 1] + a[0, 2] + a[1, 2]
    shear = lambda a: a[3, 3] + a[4, 4] + a[5, 5]
    bv = (diag(c) + 2 * off(c)) / 9
    gv = (diag(c) - off(c) + 3 * shear(c)) / 15
    br = 1 / (diag(s) + 2 * off(s))
    gr = 15 / (4 * diag(s) - 4 * off(s) + 3 * shear(s))
    b, g = (bv + br) / 2, (gv + gr) / 2
    return dict(B_voigt_GPa=float(bv), B_reuss_GPa=float(br),
                G_voigt_GPa=float(gv), G_reuss_GPa=float(gr),
                B_GPa=float(b), G_GPa=float(g), B_over_G=float(b/g),
                E_GPa=float(9*b*g/(3*b+g)), poisson=float((3*b-2*g)/(2*(3*b+g))),
                min_stiffness_eigenvalue_GPa=float(eigenvalues.min()))


def directional_young(c_gpa,direction):
    """Uniaxial Young modulus along a Cartesian direction, engineering Voigt.

    For engineering shear compliance, 1/E(n)=v.T S v where the stress/extension
    projection v=(nx^2,ny^2,nz^2,ny*nz,nx*nz,nx*ny). Do not insert a second
    factor of two in the projection's shear components.
    """
    vrh(c_gpa)
    n=np.asarray(direction,float)
    if n.shape!=(3,) or not np.isfinite(n).all() or np.linalg.norm(n)==0:
        raise ValueError('Finite nonzero Cartesian direction required')
    x,y,z=n/np.linalg.norm(n)
    v=np.array([x*x,y*y,z*z,y*z,x*z,x*y])
    return float(1/(v@np.linalg.inv(np.asarray(c_gpa,float))@v))


def series_asr(thickness_nm, conductivity_s_cm, interface_asr=()):
    """1-D series ionic area-specific resistance in ohm cm^2."""
    h, sigma = np.asarray(thickness_nm, float), np.asarray(conductivity_s_cm, float)
    r = np.asarray(interface_asr, float)
    if (h.ndim != 1 or sigma.shape != h.shape or h.size == 0 or r.ndim != 1
            or not all(np.isfinite(a).all() for a in (h, sigma, r))
            or (h < 0).any() or (sigma <= 0).any() or (r < 0).any()):
        raise ValueError('Finite aligned layers, h>=0, sigma>0 and interface R>=0 required')
    return float(np.sum(h * 1e-7 / sigma) + r.sum())


def pareto_mask(values, directions):
    """Complete finite rows only; direction is min or max per objective."""
    a = np.asarray(values, float)
    if a.ndim != 2 or len(directions) != a.shape[1] or not directions:
        raise ValueError('Expected a nonempty objective list matching columns')
    if any(d not in ('min', 'max') for d in directions):
        raise ValueError('Each direction must be min or max')
    valid = np.isfinite(a).all(axis=1)
    a = a * np.array([1 if d == 'min' else -1 for d in directions])
    result = np.zeros(len(a), dtype=bool)
    for i in np.flatnonzero(valid):
        result[i] = not np.any(np.all(a[valid] <= a[i], axis=1)
                               & np.any(a[valid] < a[i], axis=1))
    return result
