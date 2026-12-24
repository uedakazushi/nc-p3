"""Period-one points and their ordinary presentations on the negative planes.

Input is rational. The coefficient field of every lift is Q(sqrt(delta)).
See sections/incidence_lifts.tex for the version over any field of characteristic zero.
"""
from __future__ import annotations

import sympy as sp

from negative_descent import _gram, describe
from verify_negative_shift_planes import A, B, J, X, Y, z as Z


def _rational(*args):
    values = tuple(sp.sympify(x, strict=True) for x in args)
    if not all(x.is_Rational for x in values):
        raise ValueError('Expected exact rational coordinates')
    return values


def plane(z, p, q, t, *, second=False):
    """(z,p,q,t) on the first plane, optionally transported by U to the second."""
    z, p, q, t = _rational(z, p, q, t)
    if not z*(z**2-1)*p*q*t:
        raise ValueError('Need z*(z^2-1)*p*q*t nonzero')
    r = -p
    if second:
        z, r, t = 1/z, r/z, -t/z
    return (p+q)/2, (r+t)/(2*z), (r-t)/2, (p-q)/2, z


def lift_data(values):
    """Validate the regular open subset of the two planes and return delta and shifts."""
    a, b, c, d, z = values = _rational(*values)
    p, q, r, t = a+d, a-d, z*b+c, z*b-c
    det = a*d-b*c
    if not z*(z**2-1)*det*p*q*t or (p+r)*(z*p+r):
        raise ValueError('Outside the open subset of the two planes')
    if not describe(values)['regular']:
        raise ValueError('Exceptional exchange line')
    delta = det/(z-1)
    maps, root = A, X
    if p+r:
        delta, maps, root = -z*delta, B, Y
    shift = [m.subs({root: sp.sqrt(delta), Z: z}) for m in maps]
    return delta, shift


def ordinary(values):
    """Yield each representative as (two sign bits, four maps, 16 by 6 relation matrix)."""
    _, maps = lift_data(values)
    edge = sp.Matrix.hstack(*_gram(values).columnspace())
    K = sp.diag(1, -1, 1, -1)
    for j in (0, 1):
        for k in (0, 1):
            shift = [J**j*K**k*m for m in maps]
            yield (j, k), shift, sp.kronecker_product(sp.eye(4), shift[0].inv())*edge


def quadric(z, eta, u, v, w):
    """Project from (p,q,t,X)=(1,1,1,0). Return coordinates and X for delta=eta X^2."""
    z, eta, u, v, w = _rational(z, eta, u, v, w)
    den = v*v-z*u*u-4*z*(z-1)*eta*w*w
    if not z*(z*z-1)*eta*w*den*(z*u-v):
        raise ValueError('Undefined projection or zero determinant')
    scale = 2*(z*u-v)/den
    return (z, sp.S.One, 1+scale*u, 1+scale*v), scale*w


def conic(eta, point, slope, n):
    """Parametrize the Walsh section by a slope and n=(z-1)p/(z+1), with q=1."""
    eta, t0, v0, k, n = _rational(eta, *point, slope, n)
    if not eta or 1+t0*t0 != 2*eta*v0*v0:
        raise ValueError('Expected a point on 1+t^2 = 2*eta*v^2')
    if not (1-2*eta*k*k)*(n*n-1):
        raise ValueError('Undefined line or parameter n')
    s = 2*(2*eta*v0*k-t0)/(1-2*eta*k*k)
    t, v = t0+s, v0+k*s
    z = (t*t-n*n)/(n*n-1)
    if not z*(z*z-1)*v*n*t:
        raise ValueError('Degenerate Walsh coordinates')
    return (z, n*(z+1)/(z-1), sp.S.One, t), v/(z-1)
