"""Intrinsic mark on the index-four extension of the Walsh period lattice."""

from collections import Counter
from fractions import Fraction
from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from walsh_period import GRAM, REV, SHIFT, disc, lifts, pair, q, residue

# Coordinates in A_M are multiplied by 16, as in walsh_period.
I_GEN = (0, 0, 4)
P_GEN = (0, 4, 14)


def subgroup(d):
    return {residue(k*sp.Matrix(I_GEN)*(4//d)) for k in range(d)}


def quotient():
    I = subgroup(4)
    orth = {x for x in disc() if pair(x, I_GEN) % 16 == 0}
    return {min(residue(sp.Matrix(x)+sp.Matrix(y)) for y in I) for x in orth}


def signs(A):
    E, H = map(sp.Matrix, [I_GEN, P_GEN])
    p = next(s for s in (-1, 1) if residue(A*E-s*E) == (0, 0, 0))
    t = next(s for s in (-1, 1) if residue(A*H-s*H) in subgroup(4))
    return p, t


def changes():
    return Counter(signs(s*SHIFT**i*REV**j) for s, i, j in lifts().values())


def smith(M):
    D = smith_normal_form(M, domain=sp.ZZ)
    return tuple(abs(D[i, i]) for i in range(M.rows))


def extensions():
    for d in [1, 2, 4]:
        L = sp.diag(1, 1, sp.Rational(1, d))
        yield d, smith(L.T*GRAM*L)


def invariants(M):
    values = set()
    for v in product(range(2), repeat=3):
        V = sp.Matrix(v)
        if any(x % 2 for x in M*V):
            continue
        values.add(Fraction(int((V.T*M*V)[0]), 4) % 2)
    return smith(M), values


def possible():
    return [(m, r) for m, r in product(range(4), range(0, 8, 2))
            if invariants(sp.Matrix([[r, -m, -4], [-m, 4, 0], [-4, 0, 0]]))
            == invariants(GRAM)]


if __name__ == "__main__":
    print("isotropic:", sorted(x for x in disc() if q(x) == 0))
    print("extensions:", list(extensions()))
    print("signs:", sorted(changes().items()))
    print("residues:", possible())
