#!/usr/bin/env python3
"""2026-12-03 / v1. Local cyclicity projection and a length-four nonreduced control."""

from itertools import combinations, product

import sympy as sp


def minors(matrix):
    pairs = tuple(combinations(range(3), 2))
    return [matrix.extract(i, j).det() for i, j in product(pairs, repeat=2)]


def main():
    args = sp.symbols("h0:8")
    a, b, c, d, e, f, g, h = args
    X = sp.Matrix([[a, b, c], [d, e, f], [g, h, -a-e]])
    z = sp.symbols("z")
    I = sp.eye(3)
    adj = X**2+z*X+(z**2-sp.trace(X**2)/2)*I
    assert ((X-z*I).adjugate()-adj).applyfunc(sp.expand) == sp.zeros(3)
    CH = X**3-sp.trace(X**2)*X/2-sp.trace(X**3)*I/3
    assert CH.applyfunc(sp.expand) == sp.zeros(3)
    alpha, beta, v = sp.symbols("alpha beta v")
    reduced = sp.rem(v**3-3*alpha*v/2-alpha*beta,
                     v**2-beta*v-alpha, v)
    assert sp.expand(reduced-(beta**2-alpha/2)*v) == 0
    print("PASS universal adjugate and local determinantal inverse, including nilpotents.")
    # Osculating length-four jet of ([1,t,t^2],[1,t,t^2]).
    # The coefficient matrices include an invertible anti-diagonal.
    a, b, c, d = sp.symbols("a b c d")
    M = sp.Matrix([[a, b, c], [b, c, d], [c, d, 0]])
    assert M.subs({a: 0, b: 0, c: 1, d: 0}).det() == -1
    assert sp.groebner([q.subs(a, 1) for q in minors(M)], d, c, b) == sp.groebner(
        [d-b**3, c-b**2, b**4], d, c, b)
    # On a=0 the minors force b=c=d=0 set-theoretically (no point at infinity).
    special = sp.groebner([q.subs(a, 0) for q in minors(M)], d, c, b)
    assert all(special.reduce(x**3)[1] == 0 for x in (b, c, d))
    print("PASS finite ambient P3 section of length four at one curvilinear point (no window claim).")


if __name__ == "__main__":
    main()
