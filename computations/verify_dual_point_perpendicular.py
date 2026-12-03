#!/usr/bin/env python3
"""Exact point-pair ranks and a direct reduced-bar test of the two-site correction."""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

import sympy as sp


def physical_perpendicular():
    x = sp.symbols("x:4")
    a = sp.symbols("a:4")
    X, I = sp.Matrix([x]), sp.eye(4)
    B = sp.Matrix([[1, 1, 1, 1], [1, 2, 3, 5], [1, 4, 9, 11], [1, 8, 27, 42]])
    # This is the four-finite Frobenius algebra of the dual-plane certificate.
    m = list(X*B)
    G = sp.groebner([xi*mi for xi, mi in zip(x, m)], *x, order="grevlex", domain=sp.QQ)
    L = sp.Matrix([1, 2, 3, 5])
    quadrics = [I[:, i]*B[:, i].T+B[:, i]*I[:, i].T for i in range(4)]
    M = sum((c*q for c, q in zip(a, quadrics)), sp.zeros(4))
    triples = tuple(combinations(range(4), 3))
    eqs = [M.extract(r, c).det() for r, c in combinations_with_replacement(triples, 2)]
    eqs.append((L.T*M*L)[0])
    for v in a:
        free = [u for u in a if u != v]
        assert list(sp.groebner([f.subs(v, 1) for f in eqs], *free, domain=sp.QQ)) == [1]
    print("PASS one physical two-site character avoids every geometric mark, on all four projective charts.")

    @lru_cache(None)
    def normal(word):
        return sp.Poly(G.reduce(sp.prod(x[i] for i in word))[1], *x)

    top = next(normal(w).monoms()[0] for w in combinations_with_replacement(range(4), 4)
               if not normal(w).is_zero)
    W = sp.Matrix(16, 16, lambda i, j: normal(tuple(sorted((i//4, i%4, j//4, j%4)))).coeff_monomial(top))
    assert W.rank() == 6
    # Pairs are actual ordered points, with successor/predecessor the transposed factor.
    marks = [(I[:, j], B[:, j]) for j in range(4)]+[(B[:, j], I[:, j]) for j in range(4)]
    rank_histogram = {}
    for s, (p, p_plus) in enumerate(marks):
        for t, (q, q_minus) in enumerate(marks):
            def value(b, c):
                left = sp.kronecker_product(q_minus, I[:, b])
                right = sp.kronecker_product(p_plus, I[:, c])
                return (left.T*W*right)[0]
            rank = sp.Matrix(4, 4, value).rank()
            assert rank == 3 if s == t else rank <= 2
            first = int(s != t)
            dimensions = (1-first, 3-first-rank, 3-rank-first, 1-first)
            assert min(dimensions) >= 0
            rank_histogram[s == t, rank] = rank_histogram.get((s == t, rank), 0)+1
    assert rank_histogram[True, 3] == 8
    assert rank_histogram.get((False, 0), 0) >= 8 and rank_histogram.get((False, 2), 0)
    print("PASS all 64 lifted rational point-pair ranks, including orthogonal and nonorthogonal pairs.")


WORDS = ("x", "y", "yx")


@lru_cache(None)
def bar_basis(n, d):
    return [(start, *word) for word in product(WORDS, repeat=n) for start in (0, 1)
            if start+sum(map(len, word)) == d]


@lru_cache(None)
def bar_rank(n, d):
    if not n:
        return 0
    source, target = bar_basis(n, d), bar_basis(n-1, d)
    if not source or not target:
        return 0
    index = {t: i for i, t in enumerate(target)}
    entries = {}
    for j, state in enumerate(source):
        start, word = state[0], state[1:]
        if start == 0 and word[0] == "y":
            entries[index[(1, *word[1:])], j] = 1
        for i in range(n-1):
            if word[i]+word[i+1] == "yx":
                column = (start, *word[:i], "yx", *word[i+2:])
                k = index[column], j
                entries[k] = entries.get(k, 0)+(-1)**(i+1)
    return sp.SparseMatrix(len(target), len(source), entries).rank()


def bar_test():
    # E=T(x,y)/(x²,xy,y²) is quadratic monomial Koszul.
    # Its dual is T(X,Y)/(YX), where left Y annihilates exactly the words
    # X^a Y^(s-a) with a>0 in degree s.
    for n in range(4):
        for d in range(n, n+4):
            betti = len(bar_basis(n, d))-bar_rank(n, d)-bar_rank(n+1, d)
            if d == n:
                expected = n if n else 1
            elif d == n+1:
                expected = n
            else:
                expected = 0
            assert betti == expected, (n, d, betti, expected)
    print("PASS direct bar homology through step three including nonzero kernel corrections 1,2,3.")


def wild_control():
    def representation(X, Y):
        n = X.rows
        zero, one = sp.zeros(n), sp.eye(n)
        block = lambda rows: sp.Matrix.vstack(*(sp.Matrix.hstack(*parts) for parts in rows))
        return (sp.eye(3*n), sp.diag(one, 2*one, 3*one),
                block(((zero, one, zero), (zero, zero, one), (zero, zero, zero))),
                block(((zero, X, zero), (zero, zero, Y), (zero, zero, zero))))

    X = sp.Matrix([[0, 1], [0, 0]])
    Y = sp.Matrix([[0, 0], [1, 0]])
    for source, target in (((X, Y), (X, Y)), ((X, Y), (Y, X)), ((X, X), (X, X))):
        def dim_intertwiners(A, B):
            n = A[0].rows
            operators = [sp.kronecker_product(sp.eye(n), a.T)-sp.kronecker_product(b, sp.eye(n))
                         for a, b in zip(A, B)]
            return n**2-sp.Matrix.vstack(*operators).rank()
        converted = representation(*source), representation(*target)
        assert dim_intertwiners(source, target) == dim_intertwiners(*converted)
        a,b,c,d = sp.symbols("a b c d")
        matrix = sum((t*M for t, M in zip((a,b,c,d), converted[0])), sp.zeros(6))
        assert sp.factor(matrix.det()-((a+b)*(a+2*b)*(a+3*b))**2) == 0
    print("PASS free-algebra intertwiners and universally triangular point action for the wild embedding.")


if __name__ == "__main__":
    physical_perpendicular()
    bar_test()
    wild_control()
