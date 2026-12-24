"""Marked elliptic curves in the analytic slice of the negative component.

The conversions are algebraic identities in the linear slice. Numerically
testing the size of a particular analytic neighborhood is not part of them.
Inputs are exact rationals. The four entries of K are read by rows.
"""
from typing import NamedTuple

import sympy as sp


class Marking(NamedTuple):
    wB: object
    wR: object
    L0: object
    Linfinity: object


class Fibers(NamedTuple):
    pairs: int
    nodal: int
    free_rank: int
    torsion: tuple


def _rat(value):
    value = sp.sympify(value)
    if value.is_Rational is not True:
        raise ValueError("use exact rational values")
    return value


def slice_point(wB,wR,L0,Linfinity):
    w,z,l,m = map(_rat,(wB,wR,L0,Linfinity))
    if not l*m or w==4 or z==4:
        raise ValueError("need four distinct points on each line and nonzero residues")
    chi = -1/(4*l)
    rho = chi*w/(w-4)
    scale = 1/(4*m*(4-z))
    return chi, (scale*rho*z,scale*rho,scale*z,scale)


def marking(chi,K):
    chi = _rat(chi)
    a,b,c,d = map(_rat,K)
    if a*d!=b*c or not chi*d*(b-chi*d)*(4*d-c):
        raise ValueError("not in the distinct four-point locus of the slice")
    return Marking(4*b/(b-chi*d), c/d, -1/(4*chi), 1/(4*(4*d-c)))


def pencil_point(L0,ratios):
    """Two consecutive entries give one row of the marked rectangle."""
    x,y,z,w = map(_rat,ratios)
    l = _rat(L0)
    if not l*x*y*z*w or x*w!=y*z or x==z or x==y:
        raise ValueError("use nonzero rank-one data with distinct rows and columns")
    # b_1=1 fixes the common multiplier.
    a1,a2,b1,b2 = x,z,sp.S.One,x/y
    chi = -1/(4*l)
    zeta = chi/(a1*a2)
    eta = zeta*(a1+a2)/2
    Y,E = (b1+b2)/2,(b1-b2)**2/16
    return chi, (eta**2*Y**2,eta**2*E,zeta*Y**2,zeta*E)


def elliptic_j(w):
    w = _rat(w)
    if w==4:
        raise ValueError("branch points coincide")
    return 256*(w-3)**3/(w-4)


def fiber_profile(wB,wR):
    """I2, I1 and Mordell-Weil data on the rational elliptic surface."""
    w,z = map(_rat,(wB,wR))
    if w==4 or z==4:
        raise ValueError("branch points coincide")
    s = 0 if w!=z else (2 if not w else 1)
    return Fibers(s,4-2*s,2-s,((2,), (4,), (2,4))[s])


def resonant(c,F,G):
    """Check the null condition for p=cJ and return intersections and period."""
    c = _rat(c)
    A,B,C = map(_rat,F)
    X,Y,Z = map(_rat,G)
    if (A*c or 4*A*C!=B*B) and (Y or X*Z):
        raise ValueError("not in the fiber over o")
    empty_D = not (A or B or C)
    empty_G = not (X or Y or Z)
    return (empty_D or empty_G, empty_D and empty_G, 2 if c*C*Y else 1)
