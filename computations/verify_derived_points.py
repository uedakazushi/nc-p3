"""Compare point extensions with opposite contractions for quantum four-space."""

from collections import Counter
from itertools import combinations, permutations, product
from math import prod

from sympy import Matrix, Rational, eye, zeros


INDICES = tuple(range(4))
PAIRS = tuple(combinations(INDICES, 2))
PARAMETERS = dict(zip(PAIRS, (2, 3, 5, 7, 11, 13)))


def commutation(i, j):
    if i == j:
        return Rational(1)
    if i < j:
        return Rational(PARAMETERS[i, j])
    return Rational(1, PARAMETERS[j, i])


def tensor(order):
    if len(set(order)) != 4:
        return 0
    return prod(-commutation(b, a) for a, b in combinations(order, 2) if a > b)


def lift(p, shift):
    """Ordinary coordinate frame, with initial nonzero component fixed to one."""
    i = next(i for i, x in enumerate(p) if x)
    assert sum(bool(x) for x in p) <= 2
    return tuple(x * commutation(i, j)**shift for j, x in enumerate(p))


def rotation(i):
    return -prod(commutation(i, j) for j in INDICES)


def move(p, power=1):
    """Return map in the canonical frame, including the trace change."""
    i = next(i for i, x in enumerate(p) if x)
    return tuple(x * (rotation(j) / rotation(i))**power
                 for j, x in enumerate(lift(p, 4 * power)))


def pairing(p, q):
    """Rank of w(p0, -, q2, -) in the window starting at 1."""
    u = lift(q, 2)
    return Matrix(4, 4, lambda j, l: sum(
        tensor((i, j, k, l)) * p[i] * u[k] for i, k in product(INDICES, repeat=2)
    )).rank()


def extensions(p, q):
    """Linearize all twelve relations between three successive arrows."""
    relations = zeros(12, 12)
    gauge = zeros(12, 4)
    for t in range(3):
        a, b, c = lift(p, t + 1), lift(q, t + 1), lift(q, t + 2)
        for k in INDICES:
            gauge[4*t + k, t] = b[k]
            gauge[4*t + k, t + 1] = -a[k]
        if t == 2:
            break
        for row, (i, j) in enumerate(PAIRS, 6*t):
            for x, y, sign in ((i, j, 1), (j, i, -commutation(i, j))):
                relations[row, 4*t + x] += sign * c[y]
                relations[row, 4*t + 4 + y] += sign * a[x]
    assert (relations * gauge).is_zero_matrix
    return 12 - relations.rank() - gauge.rank()


def normal_pair(i, j, k):
    """The first-order transition in the transverse coordinate k."""
    assert len({i, j, k}) == 3 and i < j
    t = commutation(i, k) / (commutation(i, j) * commutation(j, k))
    return tuple(1 if v == i else (t if v == j else 0) for v in INDICES)


def graph_sample():
    vertices = [tuple(int(i == j) for i in INDICES) for j in INDICES]
    base = [tuple(int(j in ij) for j in INDICES) for ij in PAIRS]
    arrows = [normal_pair(i, j, k) for i, j in PAIRS for k in INDICES if k not in (i, j)]
    return vertices + base + [move(p, -1) for p in base] + arrows


def lattice():
    """Use the ordered classes O, O(1), O(2), O(3) for the Euler pairing."""
    x = Matrix([[0, 0, 0, -1], [1, 0, 0, 4], [0, 1, 0, -6], [0, 0, 1, 4]])
    e = Matrix([-1, 3, -3, 1])
    E = Matrix([[1, 4, 10, 20], [0, 1, 4, 10], [0, 0, 1, 4], [0, 0, 0, 1]])
    assert (x - eye(4))**4 == zeros(4)
    assert x.T * E * x == E and E * x**(-4) == -E.T
    twist = eye(4) - e * e.T * E
    assert twist == eye(4) + (x - eye(4))**3
    assert twist.T * E * twist == E
    assert twist * x == x * twist
    return x, twist, E


if __name__ == "__main__":
    lattice()
    for order in permutations(INDICES):
        assert tensor(order[1:] + order[:1]) == rotation(order[0]) * tensor(order)
    sample = graph_sample()
    hist = Counter()
    for p, q in product(sample, repeat=2):
        r = pairing(p, q)
        h = extensions(p, q)
        assert h == 2 - r + (p == q)
        assert r == pairing(q, move(p, -1))
        assert extensions(q, move(p, -1)) == 2 - r + (q == move(p, -1))
        hist[p == q, h] += 1
    print("Euler, Serre, twist, 24 trace changes and", len(sample)**2, "ordered pairs")
    print("equal, Ext1 dimension, count:", sorted(hist.items()))
    p = sample[4]
    print("on edge 01:", p, "return", move(p), "inverse", move(p, -1))
