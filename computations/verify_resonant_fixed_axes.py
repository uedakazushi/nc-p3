#!/usr/bin/env python3
"""Four rotations of the resonant edge ideals, with no parameter inversion."""
from collections import defaultdict

import sympy as sp

from verify_resonant_boundary_classification import (
    A, B, C, X, Y, Z, a, p, q, tensor,
)

u, x, y, t, v, z, w, r = sp.symbols("u x y t v z w r")
i = a**2
left, right = (u, x, y, t), (v, z, w, r)
mod = a**4 + 1


def same(rows, model):
    variables = sorted(set().union(*(f.free_symbols for f in rows + model + [mod])),
                       key=str)
    def basis(polys):
        return sp.groebner(polys + [mod], *variables, domain=sp.QQ).polys
    assert basis(rows) == basis(model)


def check(chart, substitutions):
    W = tensor(chart, substitutions)
    assert all((word.count(0) + word.count(3)) % 2 == 0 for word in W)
    for k in range(4):
        for axis in [(0, 3), (1, 2)]:
            rows = defaultdict(lambda: sp.Integer(0))
            for word, c in W.items():
                j, h, m, n = word[k:] + word[:k]
                if j in axis and h in axis:
                    rows[m, n] += c * left[j] * right[h]
            polynomials = list(rows.values())
            if axis == (0, 3) and C in substitutions:
                same(polynomials, [t*v - u*r - i*q*t*r])
                continue
            if axis == (0, 3):
                step = t*v - u*r
                target = A*u*u + B*u*t + C*t*t if chart == 'A' else C*t*t
                graph = {v: u, r: t}
            else:
                step = x*w + i*y*z
                target = X*x*x if chart == 'A' else i*X*x*x + Y*x*y - Z*y*y
                graph = {z: x, y: (-i)**k*y, w: (-i)**(k+1)*y}
            same(polynomials, polynomials + [step])
            same([f.subs(graph, simultaneous=True) for f in polynomials], [target])


if __name__ == '__main__':
    check('A', {q: 0})
    check('B', {C: 0})
    check('B', {q: C*Y/2})
    print("3 branches x 4 rotations x 2 axes: exact ideals over Q[a]/(a^4+1)")
