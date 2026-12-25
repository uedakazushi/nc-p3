"""Symplectic septads, nonorthogonal pairs and singular members of the third pencil."""
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_polar import DG, normalize
from plane_cayley_segre import V, segre


def pairing(a, b):
    return (((a >> 3) & b) ^ ((b >> 3) & a)).bit_count() % 2


def septads(selected=(), later=tuple(range(1, 64))):
    if len(selected) == 7:
        yield selected
    elif len(selected)+len(later) >= 7:
        for j, a in enumerate(later):
            rest = tuple(b for b in later[j+1:] if pairing(a, b))
            yield from septads(selected+(a,), rest)


@cache
def incidence():
    blocks = list(septads())
    count = Counter(pair for block in blocks for pair in combinations(block, 2))
    return len(blocks), len(count), set(count.values())


def singular_parameters(first, second):
    # Bidegree (1, 3) pencil. With (h:l) fixed, both linear coefficients
    # vanish for the singular parameter, so use whichever evaluation is nonzero.
    conditions = sp.Matrix([[a*h**3, a*h*h*l, a*h*l*l, a*l**3,
                             b*h**3, b*h*h*l, b*h*l*l, b*l**3]
                            for (a, b), (h, l) in zip(first, second)])
    basis = conditions.nullspace()
    assert len(basis) == 2
    pts = []
    for h, l in second:
        cubics = sp.Matrix([h**3, h*h*l, h*l*l, l**3])
        rows = sp.Matrix([[v[:4, :].dot(cubics), v[4:, :].dot(cubics)] for v in basis])
        assert rows.rank() == 1
        pts.append(list(rows.columnspace()[0]))
    return pts


def third(first, second):
    x, y = segre(first), segre(second)
    a, b = DG.subs(dict(zip(V, x))).dot(y), DG.subs(dict(zip(V, y))).dot(x)
    z = b*x-a*y
    w = segre(singular_parameters(first, second))
    assert a*b and any(w)
    return sp.Matrix.hstack(w, x, y).rank(), sp.Matrix.hstack(w, z).rank()


if __name__ == '__main__':
    print('septads, pairs, multiplicities:', incidence())
    print('ranks:', third(normalize(2, 3, 5), normalize(11, 31, 89)))
