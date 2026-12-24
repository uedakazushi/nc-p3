"""Hyperplanes for persistence of lines and the nodes of the Segre cubic."""

from collections import Counter
from itertools import combinations

import sympy as sp


def incidence(triples):
    return [frozenset(t) for t in triples.split()]


def gram(triples):
    return sp.Matrix([[3 if i == j else -1 if x & y else 1
                       for j, y in enumerate(triples)]
                      for i, x in enumerate(triples)])


def segre():
    pairs = list(combinations('12345', 2))
    triples = [frozenset(j for j, p in enumerate(pairs) if set(p) <= set(t))
               for t in combinations('12345', 3)]
    # Order the lines by the complementary edge.
    order = [next(s for s in triples if all(not set(pairs[j]) & set(p)
                                             for j in s)) for p in pairs]
    labels = (12, -13, -24, 34, -25, 45, -14, 23, 15, -35)
    rows = sp.Matrix([[(1 if i in str(abs(a))+'6' else -1) * (1 if a > 0 else -1)
                       for i in '123456'] for a in labels])
    assert len({abs(a) for a in labels}) == 10
    assert rows*sp.ones(6, 1) == sp.zeros(10, 1) and rows.rank() == 5
    assert rows*rows.T == 2*gram(order)
    # Restrict the Hessian at every singular point to the zero-sum subspace.
    basis = sp.eye(5).col_join(-sp.ones(1, 5))
    for r in rows.tolist():
        assert (basis.T*sp.diag(*r)*basis).rank() == 4
    return order


def flats(triples):
    """Map each closed line subset to the exact rank of its Gram columns."""
    g = gram(triples)
    n = len(triples)
    answer = {}
    for mask in range(1 << n):
        sub = tuple(i for i in range(n) if mask >> i & 1)
        # A row belongs to the rational span precisely when it annihilates
        # the entire right kernel of the selected rows.
        r = g[list(sub), :]
        kernel = r.nullspace()
        closed = tuple(i for i in range(n)
                       if all((g[i, :]*v)[0] == 0 for v in kernel))
        if sub == closed:
            answer[sub] = n-len(kernel)
    return answer


def counts(triples):
    data = flats(triples)
    return sorted(Counter((r, len(s)) for s, r in data.items()).items())


def examples():
    return {'D4a': incidence('012 034 135 245'),
            'D4b': incidence('012 034 056 789'),
            'D5': incidence('012 034 056 137 247 789'),
            'E6': segre()}


if __name__ == '__main__':
    for name, triples in examples().items():
        print(name, counts(triples))
