"""Quadratic divisors above the marked quadrangle in the negative component.

The eight types are geometric positions on an oriented projective line.
The last one, INTERIOR, has a parameter w != 0, including w=4 for a double
point. HARMONIC is the interior configuration with w=0. The order on
each pair of endpoints is only an aid for comparing the data.
"""
from itertools import product
from typing import NamedTuple

import sympy as sp


LINE, LEFT_DOUBLE, RIGHT_DOUBLE, ENDS, LEFT_SIMPLE, RIGHT_SIMPLE, HARMONIC, INTERIOR = range(8)
SMALL = (LINE, LEFT_DOUBLE, RIGHT_DOUBLE)
AVOIDING = (HARMONIC, INTERIOR)
REVERSE = (LINE, RIGHT_DOUBLE, LEFT_DOUBLE, ENDS, RIGHT_SIMPLE, LEFT_SIMPLE, HARMONIC, INTERIOR)


class Decoration(NamedTuple):
    even: int
    odd: int

    @property
    def dimension(self):
        return int(INTERIOR in self)

    @property
    def marked_lines(self):
        return 2 - self.count(LINE)

    @property
    def integral_nodal(self):
        return self.marked_lines == 2 and any(t in AVOIDING for t in self)


def _number(z):
    value = sp.cancel(sp.sympify(z))
    if not all(term.is_Rational is True for term in value.as_real_imag()):
        raise ValueError("use an exact Gaussian rational")
    return value


def _holonomy(p):
    value = _number(p)
    if value in (0,1):
        raise ValueError("need a nontrivial multiplicative holonomy")
    return value


def coordinate(p,r):
    """Modular coordinates of the closed representative from triangle transport."""
    p,r = _holonomy(p),_number(r)
    if not r:
        raise ValueError("triangle transport must be invertible")
    return sp.cancel((1+p)**2/p),sp.cancel((r+p/r)**2/p)


def act(pair,turn,sense):
    """Move the marked coordinate lines by j |-> turn+sense*j mod 4."""
    if sense not in (-1,1):
        raise ValueError("orientation has sign +1 or -1")
    result = [None,None]
    for j,kind in enumerate(pair):
        u = (turn+sense*j)%4
        result[u%2] = kind if u<2 else REVERSE[kind]
    return Decoration(*result)


def classes(p,N):
    """List divisor types for a fixed closed representative."""
    p,N = _holonomy(p),_number(N)
    symmetries = [(k,s) for k,s in product(range(4),(1,-1))
                  if (s==1 or p==-1) and (not N or (-1)**k==s)]
    types = range(8) if N==1 else SMALL
    reps = {min(act(pair,k,s) for k,s in symmetries)
            for pair in product(types,repeat=2) if any(t in SMALL for t in pair)}
    return sorted(reps)


def incidence(p,N,pair):
    """Other components: W=Walsh, P=central, Q=L(1,1,2), L=four planes."""
    p,N = _holonomy(p),_number(N)
    if len(pair)!=2 or any(t not in range(8) for t in pair):
        raise ValueError("invalid decoration")
    if not any(t in SMALL for t in pair) or (N!=1 and not all(t in SMALL for t in pair)):
        raise ValueError("the two divisors are not allowed over this representative")
    m = Decoration(*pair).marked_lines
    return frozenset(name for name,test in (
        ('W', p==-1), ('L', N==1 and m==0), ('Q', N==1 and m<2),
        ('P', p==-1 and N==1 and m<2)) if test)


def nodal_markings(d,plus,minus):
    """Return Y0(4) and X0(2) coordinates for both possible limits.

    None is the width-two cusp of a small resolution. It does not give
    an integral nodal limit in that ruling.
    """
    d = _number(d)
    _holonomy(d*d)

    def limit(a,t):
        if t is None:
            return None
        return sp.cancel(a+1/a),sp.cancel(4*a*_number(t)/(a+1)**2)
    return limit(d,plus),limit(-d,minus)


def arc(t,plus,minus):
    """(Q,x,y,z) on the ordinary double point, t is a formal variable."""
    u,v = (1/t if a is None else _number(a) for a in (plus,minus))
    q = t**3
    return tuple(map(sp.cancel,(q,-q*v,q*u,-q*u*v)))
