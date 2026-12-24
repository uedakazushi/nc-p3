"""Exact E6 checks for the anticanonical family with fixed plane section.

The tuple (a0,...,a6) means a0*d + sum ai*ei in the diagonal lattice.
On the flex locus use a pair over F3 for each of D-L,p1,...,p6.
"""

from collections import Counter, deque
from itertools import combinations, product

import sympy as sp


def dot(x, y):
    return x[0]*y[0] - sum(a*b for a, b in zip(x[1:], y[1:]))


def combine(*terms):
    return tuple(sum(c*v[i] for c, v in terms) for i in range(7))


D, *E = [tuple(int(i == j) for i in range(7)) for j in range(7)]
H = (3,) + (-1,)*6
ROOTS = tuple(combine((1, E[i]), (-1, E[i+1])) for i in range(5)) + (
    (1, -1, -1, -1, 0, 0, 0),
)


def reflect(x, r):
    return combine((1, x), (dot(x, r), r))


def orbit(x, steps):
    todo = deque([x])
    seen = {x}
    while todo:
        for y in steps(todo.popleft()):
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def weyl_orbit(x, generators=ROOTS):
    return orbit(x, lambda v: (reflect(v, r) for r in generators))


def reflection_permutations(vectors, generators=ROOTS):
    position = {v: i for i, v in enumerate(vectors)}
    return [tuple(position[reflect(v, r)] for v in vectors) for r in generators]


def group_order():
    """Enumerate permutations of the 27 lines, using a faithful action."""
    lines = sorted(weyl_orbit(E[0]))
    perm = reflection_permutations(lines)
    return len(orbit(tuple(range(27)), lambda g: (tuple(g[i] for i in p) for p in perm)))


def gram_check():
    roots = weyl_orbit(ROOTS[0])
    gram = sp.Matrix([[-dot(x, y) for x in ROOTS] for y in ROOTS])
    pairing = sp.Matrix([[dot(x, y) for x in ROOTS] for y in sorted(roots)])
    assert len(roots) == 72 and gram.det() == 3
    assert pairing.T * pairing == 24*gram
    assert {dot(H, x) for x in roots} == {0}
    lines = weyl_orbit(E[0])
    assert len(lines) == 27
    assert {dot(H, x) for x in lines} == {1}
    assert {dot(x, x) for x in lines} == {-1}
    histogram = Counter(v[0] for v in weyl_orbit(D))
    assert histogram == {1: 1, 2: 20, 3: 30, 4: 20, 5: 1}
    return gram


FLEXES = tuple(product(range(3), repeat=2))
ZERO = (0, 0)


def sum3(points):
    return tuple(sum(v) % 3 for v in zip(*points))


def value(mark, a):
    return tuple(sum(c*p[i] for c, p in zip(a, mark)) % 3 for i in range(2))


def marking_step(mark, r):
    z = value(mark, r)
    return tuple(tuple((v+dot(b, r)*t) % 3 for v, t in zip(p, z))
                 for b, p in zip((D, *E), mark))


def flex_seed():
    for six in combinations(FLEXES, 6):
        if sum3(six) != ZERO:
            continue
        avoid = {sum3(triple) for triple in combinations(six, 3)}
        for d in FLEXES:
            if d not in avoid:
                yield (d, *six)


def flex_check():
    """Compare generation by the six simple reflections with wall avoidance."""
    seeds = set(flex_seed())
    assert len(seeds) == 24
    roots = weyl_orbit(ROOTS[0])
    for x in seeds:
        assert value(x, H) == ZERO and all(value(x, r) != ZERO for r in roots)
        counts = Counter(value(x, a) for a in weyl_orbit(E[0]))
        assert counts == {p: 3 for p in FLEXES}

    def neighbors(mark):
        for j in range(1, 6):
            yield mark[:j] + (mark[j+1], mark[j]) + mark[j+2:]
        yield marking_step(mark, ROOTS[-1])

    markings = orbit(min(seeds), neighbors)
    assert {(x[0], *sorted(x[1:])) for x in markings} == seeds
    assert len(markings) == 17280
    return len(markings)


if __name__ == "__main__":
    print("Gram determinant", gram_check().det())
    size = group_order()
    assert size == 51840
    print("Weyl group", size)
    print("Orbit over the cyclic cubic", flex_check())
