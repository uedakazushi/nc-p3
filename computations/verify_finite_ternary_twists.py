"""Symbolic two-cut identities in independent variables over Q."""
from itertools import product

import sympy as sp


def check_invertible():
    b = sp.Matrix(2, 2, sp.symbols("b:4"))
    x = sp.Matrix(sp.symbols("x:2"))
    y = sp.Matrix(sp.symbols("y:2"))
    xy = x.dot(b*y)
    cut = sp.Matrix(2, 2, lambda i, j: xy*b[i, j] - (y.T*b)[i]*(x.T*b)[j])
    assert sp.expand(cut.det()-b.det()*xy*(xy-y.dot(b*x))) == 0
    j = sp.Matrix([[0, -1], [1, 0]])*b.T
    assert (j*j+b.adjugate()*b.T).applyfunc(sp.expand).is_zero_matrix
    print("PASS: binary determinant and the square of the graph projectivity")


def cut(w, order):
    entries = list(product(range(3), repeat=2))

    def at(i, j):
        args = dict(zip(order, entries[i]+entries[j], strict=True))
        return w[tuple(args[h] for h in range(4))]
    return sp.Matrix(9, 9, at)


def check_rank_two():
    # Symbols 0,1,2 are t,x,y. Check compatibility at all four positions.
    a, b, c, d = sp.symbols("a b c d")
    coeffs = [a, b, c, d]

    def ternary(word):
        if 2 not in word:
            return coeffs[sum(word)]
        return {(1, 2, 2): 1, (2, 1, 2): -1, (2, 2, 1): 1}.get(word, 0)

    w = {}
    for u in product(range(3), repeat=4):
        values = {ternary(u[:i]+u[i+1:]) for i in range(4) if not u[i]}
        assert len(values) <= 1
        w[u] = values.pop() if values else 0

    g = sp.Matrix([[a, b], [b, c]])
    k = [4, 5, 7, 8]
    for order, sign in [((0, 1, 2, 3), 1), ((1, 2, 0, 3), -1)]:
        m = cut(w, order)
        assert m[:2, :2] == g
        # Both transverse blocks use tt,tx. Clear the pivot determinant.
        u, v = m.extract([0, 1], k), m.extract(k, [0, 1])
        schur = v*g.adjugate()*u
        assert schur[-1, -1] == sign*a
        assert schur.subs({a: 0, c: 0}).is_zero_matrix
        assert m[:2, :2].subs({a: 0, c: 0}).det() == -b*b

    t, x, y = sp.symbols("t x y")
    p, q = sp.Matrix([t, x, y]), sp.Matrix([-t, x, y])
    contraction = sp.kronecker_product(p, q).T*cut(w, range(4)).subs({a: 0, c: 0})
    expected = sp.zeros(3)
    expected[0, 1] = expected[1, 0] = -b*t*t+d*x*x+y*y
    assert (contraction.reshape(3, 3)-expected).applyfunc(sp.expand).is_zero_matrix
    print("PASS: all transverse contractions, opposite signs, zero corrections and the conic")


if __name__ == '__main__':
    check_invertible()
    check_rank_two()
