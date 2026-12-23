"""Check shifts, twisted conjugation and the ordinary top lines over QQ."""
from itertools import product

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from component_charts import row_rank
from finite_rank_recognition import recognize
from indexed_comparison import primitive, rotate
from split_graded import (G_0, G_2, G_ISO, I4, N, compare, datum, first_shift,
                          indexed_key, jordan, kernel, linear_order, nakayama, relations,
                          top_line, torus)
from split_inverse import recover
from split_representatives import I, J, Z, representative


L = G_0.inv()*G_2
B = sp.diag(J, Z)
BASE = [
    (datum('isolated', 1, 0), Matrix([[0, -2, 0, 0], [-1, -3, 3, 3],
                                      [0, 0, 0, -2], [-1, -1, -1, -3]])),
    (datum('eighth', 0, 1, 0), Matrix([[0, 1, 0, 1], [-1, 0, 1, 2],
                                       [0, 1, 0, -1], [1, 2, 1, 0]])),
    (datum('eighth', 2, 1, 0), Matrix([[0, 0, -1, 0], [1, 1, -1, -1],
                                       [-1, 0, 0, 0], [-1, -1, -1, -1]])),
    (datum('jordan', 1, 1), sp.diag(Matrix([[-1, -1], [-1, 1]]), Matrix([[0, -2], [-2, 0]]))),
    (datum('jordan', -1, 1), sp.diag(Matrix([[1, -1], [-1, -1]]), Matrix([[0, -2], [2, 0]]))),
]


def _preserves(r, a, b):
    assert a.det() and b.det()
    dual = kernel(r.T).T
    assert (dual*kron(a, b)*r).applyfunc(sp.expand).is_zero_matrix


def _edge_witness(source, target, g):
    dual = kernel(target.T).T
    system = Matrix.hstack(*[(dual*kron(g, I4[:, i]*I4[:, j].T)*source).reshape(60, 1)
                              for i, j in product(range(4), repeat=2)])
    rows = kernel(system)
    assert rows.shape == (16, 1)
    return rows.reshape(4, 4)


def verify_shifts():
    for p, expected in BASE:
        w = representative(*indexed_key(p), window=True)
        r = representative(*indexed_key(p))
        s = Matrix.hstack(*Matrix(16, 16, rotate(tuple(w), 1)).columnspace())
        g = first_shift(p)
        assert s.shape == (16, 6) and g.det() and expected.det()
        assert primitive(_edge_witness(r, s, g)) == primitive(expected)
        assert (kernel(s.T).T*kron(g, expected)*r).is_zero_matrix
    print('five first shifts, complementary matrices and rank-fifteen systems')


def verify_stabilizers():
    a, b, t = sp.symbols('a b t')
    r = representative('jordan')
    d = sp.diag(I, t*I)
    _preserves(r, d, d)
    _preserves(r, B, B)
    assert B*B == sp.diag(-I, I)
    for e in (1, -1):
        g = jordan(e, b)
        assert g*B == -B*g and g*d == d*g
    assert jordan(1, b)*B == -jordan(-1, -b)

    r = representative('isolated')
    u = torus(-3, a, b)
    _preserves(r, u, u)
    assert G_ISO*u == u*G_ISO

    r = representative('extra', 1)
    u, v = torus(-1, a, b), torus(-1, a, -b)
    _preserves(r, u, u)
    assert N*L == -L*N and N*N == torus(-1, 0, -1)
    assert N**4 == -I4 and L*L == 2*torus(-1, 1, -1)
    assert torus(-1, 1, -1)**2 == 2*N*N
    assert u*N == N*u and u*L == L*u
    t0, t1 = torus(-1, 1, 0), torus(-1, 0, 1)
    classes = [c*f for c in (I4, N, L, N*L) for f in (t0, t1)]
    assert row_rank([list(c) for c in classes]) == 8
    for g in (G_0, G_2):
        assert g*u == v*g
        _preserves(r, N, g*N*g.inv())
        _preserves(r, L, g*N*L*g.inv())
    print('torus on all three edges, finite generators, action and eight independent matrices')


def verify_top(p, full=False):
    r = relations(p)
    assert recover(r) == indexed_key(p)
    v = top_line(r)
    n = nakayama(p)
    assert Matrix(4, 64, v) == -n*Matrix(64, 4, v).T
    assert row_rank(r.row_join(kron(n, n)*r).tolist()) == 6
    if p[0] == 'eighth':
        assert 6-row_rank(((kron(n, n)-sp.eye(16))*r).tolist()) == p[1]
    for i in range(4):
        w = Matrix(16, 16, rotate(v, i))
        # Across the seam, the second letter is transported by Nakayama.
        expected = r if i < 3 else kron(I4, n)*r
        assert row_rank(w.tolist()) == row_rank(w.row_join(expected).tolist()) == 6
    if full:
        assert recognize(Matrix(16, 16, v), as_only=True) is True
    h = linear_order(p)
    if h != 'infinite':
        assert n**h == I4 and all(n**j != I4 for j in range(1, h))
    return sum(t != 0 for t in v), max(map(abs, v))


def verify():
    verify_shifts()
    verify_stabilizers()
    counts = [verify_top(p, True) for p, _ in BASE]
    assert counts == [(204, 81), (162, 8), (184, 5), (56, 1), (56, 1)]
    print('base tensors: support and height', counts)
    for p in [datum('isolated', 1, 2), datum('isolated', 3, -1), datum('isolated', 0, 1),
              datum('eighth', 0, 1, 2), datum('eighth', 2, 2, 1),
              datum('jordan', 1, 2), datum('jordan', -1, '-5/3')]:
        verify_top(p)
    print('seven nonidentity shifts: four relation spaces and linear Nakayama')
    for j in (0, 2):
        p = datum('eighth', j, 1, 0)
        q = datum('eighth', j, 3, 4)
        t = datum('eighth', j, 1, 1)
        assert compare(p, q)['rational_graded_isomorphism']
        assert not compare(p, t)['rational_graded_isomorphism']
        g = torus(-1, 2, -1)
        assert row_rank(relations(q).row_join(kron(g, g)*relations(p)).tolist()) == 6
    print('two explicit rational conjugations and distinct norm square classes')


if __name__ == '__main__':
    verify()
