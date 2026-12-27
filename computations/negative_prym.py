"""Finite checks of the smooth elliptic stratum of the marked 2-torsion component Q_{4,2}.

The group calculation is on eight-torsion.  It checks descent and the
period test on this finite subset only.  No smoothness is inferred by sampling.
"""

from collections import Counter, defaultdict
from itertools import combinations, product

import sympy as sp


def decompositions(nodes):
    """Each repeated root is entered once among the two extra points."""
    if nodes not in (0, 1, 2):
        raise ValueError('The integral curve has at most two nodes')
    base = set(range(6 - nodes))
    for extra in combinations(range(nodes, 6 - nodes), 2 - nodes):
        a, b = (*range(nodes), *extra)
        four = base.difference(extra)
        for pair in combinations(sorted(four), 2):
            yield a, b, frozenset(pair), frozenset(four.difference(pair))


def check_flags():
    counts = []
    for n in range(3):
        rows = list(decompositions(n))
        assert len(rows) == len(set(rows))
        counts.append((len(rows), sum(a in t or b in s for a, b, s, t in rows)))
    assert counts == [(90, 0), (24, 12), (6, 4)]
    flags = Counter()
    theta = Counter()
    for a, b, s, t in decompositions(0):
        # Modulo the all-ones vector, the two disjoint pairs add to eta.
        eta = frozenset((a, b))
        assert (s ^ t ^ eta) == set(range(6))
        flags[eta, frozenset((s, t))] += 1
        theta[eta, frozenset((s | {a}, t | {b}))] += 1
    assert Counter(flags.values()) == {2: 45}
    assert Counter(theta.values()) == {1: 90}
    return counts


def check_torsion(d):
    """B=(Z/4)x(Z/8), E=(Z/8)^2. Test all line pairs with these lifts."""
    def inv(y, c):
        return ((c[0] - y[0]) % 8, (c[1] - y[1]) % 8)

    def image(y):
        return y[0] % 4, y[1]

    def point(y):
        return min(image(y), image(inv(y, d)))

    s = (0, 4)
    assert d != (0, 0) and all(i % 2 == 0 for i in d)
    colors = (d, (d[0]+4, d[1]))
    pairs = [defaultdict(set), defaultdict(set)]
    branch = [set(), set()]
    for y in product(range(8), repeat=2):
        double = tuple(2*q % 8 for q in y)
        for i, c in enumerate(colors):
            pairs[i][point(y)].add(min(y, inv(y, c)))
            if double == c:
                branch[i].add(point(y))
    assert not branch[0] & branch[1] and all(len(g) == 2 for g in branch)
    for i in range(2):
        assert {z for z, lifts in pairs[i].items() if len(lifts) == 1} == branch[1-i]
        assert max(map(len, pairs[i].values())) == 2
    signs = (1, -1) if image(inv(d, (0, 0))) == d else (1,)
    translations = list(product((0, 4), repeat=2))
    periods = Counter()
    for (a, u), (b, v) in product(pairs[0].items(), pairs[1].items()):
        for x, y in product(u, v):
            common = {x, inv(x, colors[0])} & {y, inv(y, colors[1])}
            assert bool(common) == (a == b)
            if common:
                continue
            transposed = tuple(min(t, inv(t, c)) for t, c in zip(
                (inv(x, d), inv(y, d)), colors))
            orbit = set()
            for sign, e in product(signs, translations):
                moved = []
                for p, c in zip((x, y), colors):
                    z = tuple((sign*i+j) % 8 for i, j in zip(p, e))
                    color = tuple(sign*i % 8 for i in c)
                    moved.append((color, min(z, inv(z, color))))
                orbit.add(tuple(p for _, p in sorted(moved)))
            predicted = d == s or a in branch[1] or b in branch[0]
            assert (transposed in orbit) == predicted
            periods[1 if predicted else 2] += 1
    return periods


def inversion():
    u, v, w = sp.symbols('u v w')
    r = w/v
    # Replace an unordered pair of sum a and product b by its image under w/x.
    def send(a, b):
        return sp.cancel(w*a/b), sp.cancel(w**2/b)

    a, b = send(r, v*r*r)
    c, e = send(1, u)
    assert (a, b, c, e) == (1, v, w/u, w*w/u)
    assert sp.cancel(e/c**2) == u and sp.cancel(e/c) == w
    return a, b, c, e


if __name__ == '__main__':
    print('Decompositions and forced period one:', check_flags())
    for d in product((0, 2), range(0, 8, 2)):
        if d != (0, 0):
            print(d, sorted(check_torsion(d).items()))
    print('Exchanged sums and products:', inversion())
