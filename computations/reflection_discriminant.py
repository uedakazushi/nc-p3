"""The two cones and the exceptional cone over a cubic, using exact forms."""
from typing import NamedTuple

import sympy as sp

T = alpha, gamma, delta, f = sp.symbols("alpha gamma delta f")
S, X, Y, Z = sp.symbols("S X Y Z")


class TwoCones(NamedTuple):
    parameter: sp.Rational
    j_intersection: sp.Rational
    j_pure_square: sp.Rational


def cones(a, b, c, d):
    """The matrix of the web. b=0 gives the five polygons in the paper."""
    return sp.diag(sp.Matrix([[alpha, -a*delta-b*f], [-a*delta-b*f, gamma]]),
                   sp.Matrix([[delta, -c*gamma-d*alpha], [-c*gamma-d*alpha, f]]))


def _rational(value):
    value = sp.sympify(value)
    if value.is_Rational is not True:
        raise ValueError("use exact rational parameters")
    return value


def two_cones(a, b, c, d):
    """Return the cross ratio and the two j-invariants in the transverse case."""
    t = 16*sp.prod(map(_rational, (a,b,c,d)))
    if t in (0, 1):
        raise ValueError("the two cones must meet transversely")
    return TwoCones(t, 256*(1-t+t*t)**3/(t*t*(1-t)**2),
                    16*(1+14*t+t*t)**3/(t*(1-t)**4))


def cubic_cone(parameter, mark):
    """One web per marked nonzero two-torsion point on the Legendre curve."""
    t = _rational(parameter)
    roots = [sp.Integer(0), sp.Integer(1), t]
    a = _rational(mark)
    if t in (0,1) or a not in roots:
        raise ValueError("expected a smooth cubic and the abscissa of a two-torsion point")
    roots.remove(a)
    b, c = roots
    return sp.diag(S, sp.Matrix([[X-a*Z, Y, 0],
                                 [Y, -(b+c)*X+b*c*Z, X],
                                 [0, X, -Z]]))
