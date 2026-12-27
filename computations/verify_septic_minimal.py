"""Minimal elliptic maps on the unique curve with four real multiplication marks."""
from itertools import product

from sympy import Matrix

from computations.verify_septic_bound import period


def minimal():
    _, _, _, form, scalar = period()
    gram = form*scalar
    ordinary, ramified = set(), set()
    for x in product(range(-2, 3), *[range(-1, 2)]*3):
        if x <= (0, 0, 0, 0):
            continue
        m = Matrix(x)
        q = (m.T*gram*m)[0]
        if q <= 4:
            ordinary.add((x, q))
        if q <= 8 and all(v % 2 == 0 for v in scalar*m):
            ramified.add((x, q//2))
    return tuple(gram.inv().diagonal()), ordinary, ramified


def graph():
    _, _, _, form, scalar = period()
    a = Matrix([1, 0, 0, 0])
    b = Matrix([1, -1, 1, 0])
    t = Matrix.hstack(a, scalar*a, b, scalar*b)
    coords = 4*t.inv()
    # Multiplication by 1-omega on the basis 1,omega.
    beta = Matrix([[1, 22], [-1, 1]])
    return (t.det(), t.T*form*t, coords, coords[2:, :] - beta*coords[:2, :])


def actions():
    u, v, w, _, scalar = period()
    a = Matrix([1, 0, 0, 0])
    b = Matrix([1, -1, 1, 0])
    vectors = (a, b, a-b, a+b)
    lines = [Matrix.hstack(x, scalar*x) for x in vectors]
    return [[tuple(i for i, plane in enumerate(lines)
                   if plane.row_join(g*x).rank() == 2) for x in vectors]
            for g in (u, v, u-v, w)], Matrix.hstack(u*a, scalar*u*a, v*a, scalar*v*a).rank()
