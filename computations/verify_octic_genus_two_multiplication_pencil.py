"""Recover the conic plane from the genus-two adjoint multiplication pencil."""
from itertools import product

import sympy as sp

from verify_octic_normalization_algebra import side


def main():
    vertices = [(0, 0), (2, 1), (3, 4), (0, 1)]
    def signs(point):
        return [side(p, vertices[(i+1) % 4], point) for i, p in enumerate(vertices)]
    points = [p for p in product(range(4), range(5)) if min(signs(p)) >= 0]
    adjoints = [p for p in points if min(signs(p)) > 0]
    extra = [p for p in points if p not in vertices]
    assert adjoints == [(1, 1), (2, 2)] and len(extra) == 4
    def weight(p, q):
        return tuple(a+b for a, b in zip(p, q))
    known = {weight(w, v): (i, j) for i, w in enumerate(adjoints)
             for j, v in enumerate(vertices)}
    others = sorted({weight(w, p) for w in adjoints for p in points} - known.keys())
    assert len(known) == 8 and len(others) == 3
    s, t = sp.symbols("s t")
    parameters = (s, t)
    matrix = sp.zeros(3, 4)
    for j, p in enumerate(extra):
        for w, coeff in zip(adjoints, parameters):
            term = weight(w, p)
            if term in others:
                matrix[others.index(term), j] += coeff
    minors = [(-1)**j * matrix[:, [i for i in range(4) if i != j]].det()
              for j in range(4)]
    divisor = sp.gcd_list(minors)
    assert sp.Poly(divisor, s, t).total_degree() == 2
    vector = [sp.cancel(m / divisor) for m in minors]
    assert matrix * sp.Matrix(vector) == sp.zeros(3, 1)
    parts = [sp.zeros(4, 1), sp.zeros(4, 1)]
    for p, v in zip(extra, vector):
        for w, coeff in zip(adjoints, parameters):
            term = weight(w, p)
            if term in known:
                i, j = known[term]
                parts[i][j] += coeff * v
    plane = (t * parts[0] - s * parts[1]).applyfunc(sp.expand)
    assert plane[:2] == [0, 0] and plane[2] != 0 and plane[3] != 0
    assert sp.expand(plane[2]*s**3 - plane[3]*t**3) == 0
    assert sp.gcd_list(list(plane)) in (1, -1)
    print("PASS: cubic minors have gcd", divisor, "; primitive plane", list(plane))


if __name__ == "__main__":
    main()
