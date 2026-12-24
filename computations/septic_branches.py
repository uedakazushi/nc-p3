"""Limits of septic marks and a pencil with degree six moving part."""

from functools import cache
from itertools import product

import sympy as sp

from septic_stable import self_adjoint_dimension, variables

k, V, d, t = sp.symbols('k V d t')
g = (k-2)*(k-3)
e = (k*k-1)*V**2-8*k*k*V+k*k*(1-k*k)
quartic = k**4+14*k*k+1


def elliptic():
    """The ratio (X1-X0)/(X3-X2) on the affine chart X3-X2=1."""
    X0, X2 = (V-k*k)/(2*k), (V-1)/2
    X = X0, X0+k, X2, X2+1
    assert sp.cancel(X[1]**2-X[0]**2-V) == 0
    assert sp.cancel(X[3]**2-X[2]**2-V) == 0
    assert sp.cancel(4*k*k*(X2**2-X0**2-2*V)-e) == 0
    assert sp.expand(sp.discriminant(e, V)-4*k*k*quartic) == 0
    return quartic


def fixed():
    """At each point of V=0 use X0=1, V as local parameter."""
    common = []
    for x, y, z in product((-1, 1), repeat=3):
        r, s = x-1, z-y
        if (r-2*s)*(r-3*s) == 0:
            assert r == s == 0
            # first derivatives of r,s are 1/2 and y/2
            common.append((x, y, z, sp.Rational(1-2*y, 2)*sp.Rational(1-3*y, 2)))
    return common


def special():
    """Net at d=0 and the hyperelliptic octic on the normalization."""
    X0, X1, X2, X3, h = variables
    U0 = X0**2
    V0 = X1**2-X0**2
    r, s = X1-X0, X3-X2
    forms = (X2**2-U0-2*V0, X3**2-U0-3*V0, h**2-(r-2*s)*(r-3*s))
    assert self_adjoint_dimension(forms) == 2
    # t^2=(k-2)/(k-3)
    octic = sp.cancel((t*t-1)**4*quartic.subs(k, (3*t*t-2)/(t*t-1)))
    assert sp.degree(octic, t) == 8 and sp.gcd(octic, octic.diff(t)) == 1
    return octic


def sextic():
    return sp.cancel(d**2*e.subs(V, -g/d))


@cache
def critical():
    f = sextic()
    assert sp.expand(f-(k*k-1)*g**2-8*d*k*k*g-d*d*k*k*(1-k*k)) == 0
    assert sp.Poly(f, k).LC() == 1
    h = sp.Poly(sp.cancel(sp.discriminant(f, k)/(2304*d**4)), d, domain=sp.ZZ)
    h11 = h.set_modulus(11)
    assert h.degree() == 12 and h.LC() == 1
    assert h11.eval(0) != 0 and h11.gcd(h11.diff()).degree() == 0
    return h, h11


if __name__ == '__main__':
    print("Pencil on the elliptic quartic", elliptic())
    print("Common zeros and leading terms", fixed())
    print("After normalizing the two nodes", special())
    h, h11 = critical()
    print("Critical values", h.degree(), "constant term", h.eval(0))
    print("Mod 11", h11.all_coeffs())
