"""Normalized directions for two conics and for a ribbon over a conic.

A cluster on two projective lines has k=s/r (None for infinity)
and l=rs, with first derivatives understood at a doubled point.
Finite inputs are rational. The pair may have a nonsplit support.
"""
from fractions import Fraction as F
from typing import NamedTuple


class Directions(NamedTuple):
    k: F | None
    l: F
    support: str


class Quotient(NamedTuple):
    u: F
    sigma: F
    period: int


def _rational(x):
    if not isinstance(x, (int, F)):
        raise ValueError("use an exact rational number")
    return F(x)


def cluster(t, h):
    """The support label uses (r,s), with inf denoting infinity."""
    v, l = 8*_rational(t), -16*_rational(h)
    if v*v-1 == 4*l:
        raise ValueError("one graph meets the cluster or a projection collapses")
    if v == 1:
        return Directions(None,l,"0,inf")
    k = (v+1)/(v-1)
    support = "inf,0" if not k else ("0,0" if not l else "distinct")
    return Directions(k,l,support)


def recover(k,l):
    """The transpose replaces k by its reciprocal and keeps l fixed."""
    if k is None:
        t = F(1,8)
    else:
        k = _rational(k)
        if k == 1:
            raise ValueError("cluster on the midpoint graph")
        t = (k+1)/(8*(k-1))
    h = -_rational(l)/16
    cluster(t,h)
    return t,h


def quotient(k,l):
    """Coordinates before pinching the two directions at u=0."""
    t,h = recover(k,l)
    a,v = 64*t*t-1,-64*h
    return Quotient(-4/(a-v),-(a+v)/(a-v),1 if not t else 2)


def limits(sigma, *, ribbon):
    """Possible pairs (degree, ell) on a smooth quadric, ell used at degree 7."""
    sigma = _rational(sigma)
    if sigma**2 == 1:
        raise ValueError("a resonant target is not a smooth quadric")
    points = {(8,None),(7,sigma)}
    if not ribbon:
        points.update({(6,None),(7,-sigma)})
    return points
