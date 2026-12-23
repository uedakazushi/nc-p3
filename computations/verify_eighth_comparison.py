"""Check comparison quadrics, the four lines and both square tests."""
from itertools import product

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from component_charts import row_rank
from eighth_comparison import (_col, _coordinates, _cubic_constraints, _involution, _other,
                               _separator, _square, _transport, character, compare_eighth,
                               PAIRS, TRIPLES)
from split_forms import cyclotomic_window
from split_graded import N, datum, relations
from verify_split_forms import CHANGE, MOVE


def verify_ideal():
    for j in (0, 2):
        r = relations(datum('eighth', j, 1, 0))
        q, c = _cubic_constraints(r, r, [N**i for i in range(4)])
        basis = {p: sp.eye(10)[k, :] for k, p in enumerate(PAIRS)}
        x = basis[2, 3]
        predicted = Matrix.vstack(basis[0, 2], basis[1, 3], basis[0, 1]-x,
                                    basis[0, 3]+(1-j)*x, basis[1, 2]-(1-j)*x)
        assert row_rank(q.tolist()) == row_rank(q.col_join(predicted).tolist()) == 5
        assert tuple(i for i, p in enumerate(TRIPLES) if len(set(p)) > 1) == c.rref()[1]
        assert all(c[:, i].is_zero_matrix for i, p in enumerate(TRIPLES) if len(set(p)) == 1)
    print('two signs, five comparison quadrics and sixteen mixed cubics')


def _witness(r, s, result):
    def valid(x, y):
        assert x.det() and y.det()
        assert row_rank(s.row_join(kron(x, y)*r).tolist()) == 6
    assert ('indexed_frames' in result) == result['rational_indexed_isomorphism']
    assert ('graded_frame' in result) == result['rational_graded_isomorphism']
    if 'indexed_frames' in result:
        valid(*(Matrix(4, 4, x) for x in result['indexed_frames']))
    if 'graded_frame' in result:
        g = Matrix(4, 4, result['graded_frame'])
        valid(g, g)


def verify_characters():
    types, exponents = (0, 2), range(4)
    forms = {(j, e): cyclotomic_window(j, e).T.rref()[0][:6, :].T
             for j, e in product(types, exponents)}
    for j in types:
        opposite = _other(forms[j, 1], N, j)
        assert row_rank(opposite.row_join(forms[2-j, 1]).tolist()) == 6
        for k, e in product(types, exponents):
            r = forms[j, 1]*CHANGE
            s = MOVE*forms[k, e]
            result = compare_eighth(r, s, matrices=True)
            assert result['fixed_relations'] == [j, k]
            assert result['geometric_graded_isomorphism'] == (j == k)
            assert result['rational_indexed_isomorphism'] == (e % 2 == 1)
            assert result['rational_graded_isomorphism'] == (j == k and e == 1)
            assert _square(sp.Rational(result['indexed_square'])/(17 if e % 2 == 0 else 1))
            if j == k and e % 2:
                assert _square(sp.Rational(result['graded_square'])/(17 if e == 3 else 1))
            else:
                assert 'graded_square' not in result
            _witness(r, s, result)
        print('source', j, 'two target types, all four character differences and rational witnesses')


def verify_norms():
    for j in (0, 2):
        r = relations(datum('eighth', j, 1, 0))
        for a, b in [(1, 2), (3, 4)]:
            s = relations(datum('eighth', j, a, b))
            result = compare_eighth(r, s, matrices=True)
            assert result['rational_indexed_isomorphism']
            assert _square(sp.Rational(result['graded_square'])/(a*a+b*b))
            assert result['rational_graded_isomorphism'] == (a == 3)
            _witness(r, s, result)
    print('agreement with the independent sum-of-squares criterion')


def _eval(coeff, x, polynomial):
    v = polynomial.zero
    for c in reversed(coeff):
        v = (v*x + sp.Rational(c)).rem(polynomial)
    return v


def verify_generators():
    z = sp.Symbol('z')
    poly = lambda t: sp.Poly(t, z, domain=sp.QQ)
    h = poly(sum(z**i for i in range(17)))
    for j, e in product((0, 2), (1, 2, 3)):
        r = cyclotomic_window(j, e).T.rref()[0][:6, :].T
        s = relations(datum('eighth', j, 1, 0))
        result = character(r)
        p, q = result['polynomial'], result['generator']
        basis, act, _, symmetric = _transport(r, s, N, N)
        _, _, endos = _involution(act, symmetric)
        x, _ = _separator(endos)
        # The map to the reference presentation is proportional to B_{-e}.
        f = Matrix.hstack(*[_col(N**((e*i) % 8)) for i in range(16)])
        y = _coordinates(basis, f)
        def value(row):
            return poly(sum(t*z**pow(3, i, 17) for i, t in enumerate(row))).rem(h)
        row = next(i for i in range(4) if any(y[i, :]))
        den = value(y[row, :])
        root = (value((x*y)[row, :])*den.invert(h)).rem(h)
        assert _eval(p, root, h).is_zero
        conjugate = poly(root.as_expr().subs(z, z**3)).rem(h)
        cycle = [root]
        for _ in range(4):
            cycle.append(_eval(q, cycle[-1], h))
        assert cycle[0] == cycle[4] and len(set(cycle[:4])) == 4
        assert cycle[e] == conjugate
    print('generator orientation checked directly at the seventeenth root in all six cases')


if __name__ == '__main__':
    verify_ideal()
    verify_norms()
    verify_generators()
    verify_characters()
