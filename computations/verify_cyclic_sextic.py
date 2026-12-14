"""All cross-ratios for an order-four homology of a canonical plane quartic."""
from collections import Counter
from functools import cache
from itertools import permutations, product

import sympy as sp
from sympy.matrices.normalforms import invariant_factors


x = sp.Symbol('x')
I = range(4)
LABELS = [(0,)+p for p in permutations((1, 2, 3))]
FACTORS = [(1, 0), (0, 1), (1, 1), (1, x)]


def local_factor(f):
    p = sp.Poly(f, x, domain=sp.QQ)
    if p.is_zero:
        return 0
    for q in (sp.Poly(x, x, domain=sp.QQ), sp.Poly(x-1, x, domain=sp.QQ)):
        while p.rem(q).is_zero:
            p = p.exquo(q)
    return p.monic().as_expr()


def factors(matrix):
    return [local_factor(f) for f in invariant_factors(matrix, domain=sp.QQ.poly_ring(x))]


@cache
def block(a, b, h):
    """Multiplication in character h. Coefficients in increasing second exponent."""
    columns = []
    for i in I:
        j = (h-i) % 4
        vec = [1]
        for k, (s, t) in enumerate(FACTORS):
            if (a[k]+i) % 4+(b[k]+j) % 4 >= 4:
                vec = [s*u+t*w for u, w in zip(vec+[0], [0]+vec)]
        columns.append(vec)
    return sp.Matrix(columns).T


def overlap(a, b, c, h):
    # The column (i,k) denotes the word (i,h-i-k,k) modulo four.
    rows = []
    for k in I:
        for row in block(a, b, (h-k) % 4).tolist():
            rows.append([row[i] if l == k else 0 for i, l in product(I, repeat=2)])
    for i in I:
        for row in block(b, c, (h-i) % 4).tolist():
            rows.append([row[(h-i-k) % 4] if l == i else 0 for l, k in product(I, repeat=2)])
    return sp.Matrix(rows)


def main():
    assert __debug__
    b = LABELS[0]
    for a in LABELS[1:]:
        for u, v in [(a, b), (b, a)]:
            assert sum((factors(block(u, v, h)) for h in I), []) == [1]*10
    counts = Counter()
    jumps = {}
    for a, c in product(LABELS[1:], repeat=2):
        fs = []
        for h in I:
            m = overlap(a, b, c, h)
            assert m.shape == (20, 16)
            fs.extend(factors(m))
        counts[fs.count(0)] += 1
        extra = [p for p in fs if p not in (0, 1)]
        if extra:
            assert a == c and fs.count(0) == len(extra) == 1
            jumps[a] = extra[0]
    assert counts == {0: 13, 1: 12}
    assert jumps == {LABELS[1]: x+1, LABELS[2]: x-2, LABELS[3]: x-2, LABELS[4]: x+1}
    print('PASS: QQ[x] Smith factors, 25 triples, 100 blocks, 4 jumps, maximum overlap 2')


if __name__ == '__main__':
    main()
