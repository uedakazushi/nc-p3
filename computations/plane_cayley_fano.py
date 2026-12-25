"""Klein net: secant differentials and the rank of conditions on cubics."""

from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_theta import M, P, octad, u, v, w

E = [tuple(int(i == j) for j in range(4)) for i in range(4)]
PAIRS = list(combinations(range(4), 2))
CUBICS = list(combinations_with_replacement(range(6), 3))
QUADRICS = [M.diff(x) for x in (u, v, w)]


def rank(rows):
    """Echelon reduction mod P."""
    basis = {}
    for original in rows:
        row = [int(a) % P for a in original]
        for j, c in enumerate(row):
            if not c:
                continue
            if j not in basis:
                basis[j] = [(a*pow(c, -1, P)) % P for a in row]
                break
            row[:] = [(a-c*b) % P for a, b in zip(row, basis[j])]
    return len(basis)


def wedge(p, q):
    return [p[a]*q[b]-p[b]*q[a] for a, b in PAIRS]


@cache
def conditions(p):
    basis = [e for i, e in enumerate(E) if i != next(j for j, x in enumerate(p) if x)]
    forms = [wedge(p, e) for e in basis]
    triples = list(product(range(3), repeat=3))
    out = {t: [0]*len(CUBICS) for t in combinations_with_replacement(range(3), 3)}
    for t in triples:
        row = out[tuple(sorted(t))]
        for j, m in enumerate(CUBICS):
            row[j] += prod(forms[a][b] for a, b in zip(t, m))
    return list(out.values())


def polar(p, q):
    return [int((sp.Matrix(p).T * m * sp.Matrix(q))[0]) % P for m in QUADRICS]


def secant_differential(p, q):
    # The quotient of the linear forms by the common mixed polar is
    # the dual of the pencil. Differentiate at the two ends separately.
    pq = polar(p, q)
    return tuple(rank([pq]+[polar(r, e) for e in E])-1 for r in (p, q))


if __name__ == '__main__':
    pts = octad()
    print('cotangent ranks at the two ends:',
          sorted({secant_differential(p, q) for p, q in combinations(pts, 2)}))
    print('ranks on cubic forms:',
          [rank(r for p in pts[:n] for r in conditions(p)) for n in range(1, 9)])
