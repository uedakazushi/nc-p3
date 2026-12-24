"""Pair collisions on curves with all four-point maps of degree two.

On five marked points the Petersen relations force ten ones. On six
there are two possibilities, which must agree on restrictions from seven.
Elliptic examples use points in a cyclic subgroup and allow simultaneous
collisions of disjoint pairs.
"""

from collections import Counter, defaultdict
from itertools import combinations, product

import sympy as sp


def five():
    sets = list(combinations(range(5), 2))
    equations = [[int(c in (a, b)) for c in sets]
                 for a, b in combinations(sets, 2) if not set(a) & set(b)]
    m = sp.Matrix(equations)
    assert m*sp.ones(10, 1) == 2*sp.ones(15, 1)
    return m.shape, m.rank()


def six():
    pairs = list(combinations(range(6), 2))
    triples = [q for q in combinations(range(6), 3) if 0 in q]
    signs = {p: i for i, p in enumerate(pairs)}
    rows = []
    for p in pairs:
        for h in range(6):
            if h in p:
                continue
            q = set(p) | {h}
            if 0 not in q:
                q = set(range(6)) - q
            row = [0]*25
            row[signs[p]] = row[15+triples.index(tuple(sorted(q)))] = 1
            rows.append(row)
    m = sp.Matrix(rows)
    for a in (0, 1):
        assert m*sp.Matrix([a]*15+[1-a]*10) == sp.ones(60, 1)
    return m.shape, m.rank()


def seven():
    # For each deleted letter h, c[h] is the common multiplicity of the
    # pairs after deletion. Recover all triples from pairs by adding h.
    labels = set(range(7))
    pairs = list(combinations(range(7), 2))
    triples = list(combinations(range(7), 3))
    for c in product((0, 1), repeat=7):
        # For each pair ij and h outside it:
        #   d[ijh] = c[h] - d[ij].
        # Choose one of the two possible values at the first pair.
        for first in (0, 1):
            d2 = {(0, 1): first}
            # Equality of d[ijh] with d[ihj] yields all other d2.
            for j in range(2, 7):
                d2[0, j] = first+c[1]-c[j]
            for i, j in pairs:
                if i != 0:
                    d2[i, j] = d2[0, i]+c[0]-c[j]
            if not all(n in (0, 1) for n in d2.values()):
                continue
            d3 = {p: c[p[2]]-d2[p[:2]] for p in triples}
            if not all(n in (0, 1) for n in d3.values()):
                continue
            if any(d2[p]+d3[tuple(sorted((*p, h)))] != c[h] for p in pairs
                   for h in labels-set(p)):
                continue
            if any(d3[p]+d3[tuple(sorted(labels-set(p)-{h}))] != 1-c[h]
                   for p in triples for h in labels-set(p)):
                continue
            yield c, sum(d2.values()), sum(d3.values())


def recovery(points, m):
    """The elliptic torus is written additively modulo m."""
    n = len(points)
    if n < 7 or len({p % m for p in points}) != n:
        raise ValueError("At least seven distinct labels are needed")
    s = {(i, j): (x+y) % m for i, x in enumerate(points)
         for j, y in enumerate(points) if i != j}
    meetings = defaultdict(set)
    for i, j in combinations(range(n), 2):
        h = s[i, j]
        assert not meetings[h] & {i, j}
        meetings[h].update((i, j))
    for i, j, k, l in combinations(range(n), 4):
        fibers = [(s[i, j], s[k, l]), (s[i, k], s[j, l]), (s[i, l], s[j, k])]
        assert len({sum(f) % m for f in fibers}) == 1
        assert all(not set(f) & set(g) for f, g in combinations(fibers, 2))
    out = [0]
    for i in range(1, n):
        a, = {(s[i, k]-s[0, k]) % m for k in range(1, n) if k != i}
        out.append(a)
    b, = {(s[0, i]-out[i]) % m for i in range(1, n)}
    assert all((b+out[i]+out[j]) % m == s[i, j] for i, j in combinations(range(n), 2))
    return out, b, dict(sorted(Counter(len(r)//2 for r in meetings.values()).items()))


if __name__ == '__main__':
    print("Five and six: equation matrices and ranks", five(), six())
    print("Seven: restrictions and total degrees", list(seven()))
    for n in (7, 8, 12):
        print(n, recovery([i+3 for i in range(n)], n))
