"""Exact invariants in the split coordinates of the Ore cone and ribbon.

The coefficient order for the binary form is 1,z,z**2. For two distinct
eigenlines the endpoints 0 and infinity are the fixed rulings. Numeric
inputs are exact algebraic numbers in SymPy. On the quadric cone component QC,
the other_components codes P, B, C-, W, N stand for CP, O_8, Q_{4,2}, Q_30, Sk.
The outputs do not separate all degenerate forms.
"""
from typing import NamedTuple

import sympy as sp


class ConeProfile(NamedTuple):
    faces: tuple
    other_components: tuple
    w: object
    j: object


def _number(x):
    z = sp.simplify(sp.sympify(x))
    if z.has(sp.Float) or z.is_algebraic is not True:
        raise ValueError("use exact algebraic numbers")
    return z


def _zero(x):
    z = sp.simplify(x)
    if z.is_zero is None:
        raise ValueError("unable to determine whether this coefficient vanishes")
    return z.is_zero


def cone_profile(kappa, lam, form):
    """Compute incident components and the elliptic invariant where defined.

    Use kappa=1 also in the Jordan case. The commutative closed class
    requires the separate polynomial test.
    """
    k, l = map(_number, (kappa, lam))
    a, b, c = map(_number, form)
    if _zero(k*l) or all(_zero(t) for t in (a,b,c)):
        raise ValueError("a cone automorphism moving the section is required")
    if _zero(k-1) and _zero(l-1):
        raise ValueError("commutative closed class")
    faces = tuple(map(sp.simplify, (l/k, k, k, 1/(k*l))))
    other = []
    if _zero(l-k**2) or _zero(l*k**2-1):
        other.append("P")
    if _zero(k+1) and _zero(l-1):
        other.append("B")
    if _zero(l+1):
        other.append("C-")
        if _zero(k**2+1):
            other.append("W")
    if _zero(l-1) and _zero(b):
        other.append("N")
    w = j = None
    if not _zero(k-1) and not _zero(a*c):
        w = sp.simplify(b**2/(a*c))
        if not _zero(w-4):
            j = sp.simplify(256*(w-3)**3/(w-4))
    return ConeProfile(faces, tuple(other), w, j)


def ribbon_relations(d1, d2):
    """Return the three shifts for t,x,y in the decorated ribbon."""
    x, y = map(_number, (d1, d2))
    if _zero(x) and _zero(y):
        raise ValueError("the decorated ribbon requires a nonzero gluing jet")
    h, k = -(x+y)/4, (x-y)/2
    return tuple(map(sp.simplify, (h, k-h, -k-h)))
