"""Two skew pairs: exact Gram matrices and the full signed monomial group."""
from collections import Counter
from itertools import permutations, product

import sympy as sp

from finite_rank_recognition import reflection_ranks

I = range(4)
PAIRS = ((0, 2), (0, 3), (1, 2), (1, 3))
WORDS = list(product(I, repeat=4))


def even(lam):
    w = sp.zeros(16)
    for word in WORDS:
        a, b, c, d = word
        support = sorted(set(word))
        if len(support) == 1:
            w[4*a+b, 4*c+d] = 1 + (a > 1)
        if len(support) == 2:
            i, j = support
            if i < 2 <= j and word.count(j) == 2:
                w[4*a+b, 4*c+d] = -lam**((b == j)+(d == j)-1) if (i, j) == (1, 3) else 1
    return w


def check_even():
    for lam in map(sp.Rational, (1, 2, -1)):
        w = even(lam)
        m = sp.zeros(6, 16)
        m[0, 0] = m[0, 10] = m[0, 15] = m[1, 5] = m[1, 10] = 1
        m[1, 15] = -1
        for row, (i, j) in enumerate(PAIRS, 2):
            m[row, 4*i+j] = lam if (i, j) == (1, 3) else 1
            m[row, 4*j+i] = 1
        assert w.rank() == m.rank() == w.col_join(m).rank() == 6
        op = sp.Matrix(16, 16, lambda i, j: w[4*(i//4)+j//4, 4*(i%4)+j%4])
        assert op.rank() == (6 if lam == 1 else 8)
        assert reflection_ranks(w) == ((8, 8) if lam == -1 else (0, 0))
        for a, b, c, d in WORDS:
            assert w[4*a+b, 4*c+d] == w[4*c+b, 4*a+d] == w[4*a+d, 4*c+b]
    print('PASS: adjacent, opposite, both forms and all six equations at 1,2,-1')


def signed_group():
    # Diagonal coefficients one; scale tensor by sqrt(2). Use sqrt(2) as tagged entry 2.
    def value(word):
        support = sorted(set(word))
        if len(support) == 1:
            return 2
        if tuple(support) not in PAIRS or word.count(support[1]) != 2:
            return 0
        return -1 if support == [1, 3] and word[0] != word[2] else 1
    coeff = {w: value(w) for w in WORDS}
    assert all(coeff[w] == coeff[w[1:]+w[:1]] for w in WORDS)
    signs = [(1,)+s for s in product((1, -1), repeat=3)]
    group = set()
    for pi in permutations(I):
        if any(pi[i ^ 1] != (pi[i] ^ 1) for i in I):
            continue
        for p, q in product(signs, repeat=2):
            if all(coeff[w] == p[a]*q[b]*p[c]*q[d]*coeff[pi[a], pi[b], pi[c], pi[d]]
                   for w in WORDS for a, b, c, d in [w]):
                group.add((pi, p, q))
    return group


def mul(g, h):
    pi, p, q = g
    rho, a, b = h

    def compose(u, v):
        return tuple(u[rho[0]]*u[rho[i]]*v[i] for i in I)
    return tuple(pi[rho[i]] for i in I), compose(p, a), compose(q, b)


def shift(g):
    pi, p, q = g
    return pi, q, p


def fibers():
    group = signed_group()
    assert len(group) == 64
    one = (tuple(I), (1,)*4, (1,)*4)
    assert all(shift(g) in group and mul(g, h) in group for g, h in product(group, repeat=2))
    inv = {g: next(h for h in group if mul(g, h) == one) for g in group}
    orbits = {frozenset(mul(mul(shift(h), g), inv[h]) for h in group) for g in group}
    assert set.union(*(set(o) for o in orbits)) == group and sum(map(len, orbits)) == 64
    def spectrum(g):
        pi, p, q = g
        def mat(v):
            return sp.Matrix(4, 4, lambda i, j: v[j] if i == pi[j] else 0)
        return tuple((-(mat(q)*mat(p))**2).charpoly().all_coeffs())
    for orbit in orbits:
        assert len({spectrum(g) for g in orbit}) == 1
    counts = Counter((len(o), spectrum(next(iter(o)))) for o in orbits)
    negative = (1, 4, 6, 4, 1)
    assert counts == {(4, negative): 4, (8, negative): 2, (16, negative): 1,
                      (16, (1, 0, -2, 0, 1)): 1}
    print('PASS: 64 shifts, graded classes', len(orbits), 'size counts', Counter(map(len, orbits)))


if __name__ == '__main__':
    check_even()
    fibers()
