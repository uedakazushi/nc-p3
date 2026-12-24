"""Characteristic foliations, reciprocal slopes and the resonant slice.

Parameters are exact Gaussian rationals unless stated otherwise. A vector
field with entries (A,B,C) has coefficient A*s**2-B*s+C. The coordinates
of the two contact fields and the local slice are separate inputs.
"""
from fractions import Fraction
from typing import NamedTuple

import sympy as sp


class LocalClass(NamedTuple):
    period: int
    ore: bool
    four_planes: bool
    resonant: bool


def _exact(x):
    value = sp.sympify(x)
    if not all(part.is_Rational is True for part in value.as_real_imag()):
        raise ValueError("please give an exact Gaussian rational")
    return value


def _field(triple):
    a,b,c = map(_exact,triple)
    return sp.Matrix([[b/2,-a],[c,-b/2]])


def _vanishes(x):
    return sp.cancel(x)==0


def local_class(p,f,g):
    """Classify in the representation, without bounding an analytic neighborhood."""
    P,F,G = map(_field,(p,f,g))
    chi,zeta = P.det(),F.det()
    eta = sp.expand(((P+F).det()-chi-zeta)/2)
    X,Y,Z = -G[0,1],2*G[0,0],G[1,0]
    empty = F.is_zero_matrix or G.is_zero_matrix
    zero = _vanishes(chi) and (
        (_vanishes(eta) and _vanishes(zeta)) or (not Y and _vanishes(X*Z)))
    flip = (P.is_zero_matrix or empty or not Y or
            (_vanishes(eta) and
             (not _vanishes(chi) or
              (not _vanishes(zeta) and bool(X)==bool(Z)))))
    return LocalClass(1 if flip else 2,empty,F.is_zero_matrix and G.is_zero_matrix,zero)


def contact_surface(m,negative,positive):
    """Return slope, T_0, anticanonical degree and least period."""
    m = _exact(m)
    if m in (0,1,-1) or negative not in (0,1) or positive not in (0,1):
        raise ValueError("invalid quadric or number of marked vertices")
    slope = sp.cancel((1+m)/(1-m))
    base = sp.cancel((slope+1/slope)**2/4)
    return slope,base,8-negative-positive,2 if base and negative and positive else 1


def birational_pair(n):
    """T_0 for two distinct closed classes with birationally conjugate foliations."""
    if not isinstance(n,int) or n<2:
        raise ValueError("n must be an integer >= 2")
    p = Fraction(-2)-Fraction(1,n*(n+1)-1)
    q = Fraction(2*n+1)
    return p**2/4,q**2/4


def resonant_arc(t,i,j,c0,b0,d0,x0,y0):
    """Specialize p=cJ, f=(0,b,d), g=(x,y,0) at fixed k=-t**4/4.

    The flags i,j select the two permissible singularities of the surface.
    The five entries after them are prescribed special values.
    """
    if i not in (0,1) or j not in (0,1):
        raise ValueError("each diagonal admits at most one point")
    c,b,d,x,y = map(_exact,(c0,b0,d0,x0,y0))
    if (c and not i) or (x and not j) or (b and y):
        raise ValueError("the proposed central fiber cannot be reached")
    if b:
        y = t**2/b
    elif y:
        b = t**2/y
    else:
        b = y = t
    return ((0,0,c if c else i*t),(0,b,d),(x if x else j*t,y,0))
