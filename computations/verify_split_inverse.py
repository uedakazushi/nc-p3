"""Frame tests for the three-component recognition, in both directions."""
import sympy as sp

from component_charts import Chart, frame_columns, row_rank
from indexed_comparison import rotate
from negative_descent import _edge
from septic_inverse import ordered_edge as septic_edge
from split_inverse import Outside, _lie, analyze, compare, recover, summary
from split_representatives import (S, T, _exceptional_window, boundary_blocks,
                                   exceptional_data, key, mixed_blocks, representative,
                                   split_edge, split_window)
from verify_split_representatives import check_blocks
from verify_septic_inverse import frames


def _columns(w, i=0):
    v = sp.Matrix(16, 16, rotate(tuple(w), i))
    return sp.Matrix.hstack(*v.columnspace())


def _check_lie(edge, dimension):
    # Independent frame derivatives, with the two scalar generators retained.
    _, directions = frame_columns(Chart('test', {}, edge, None))
    basis = _lie(edge)
    assert len(basis) == dimension == 30-row_rank(directions.tolist())
    for g, h in basis:
        assert g.trace() == h.trace() == 0
        v = (sp.kronecker_product(g, sp.eye(4))+sp.kronecker_product(sp.eye(4), h))*edge
        assert edge.row_join(v).rank() == 6


def _reject(e):
    try:
        recover(e)
    except Outside:
        return
    raise AssertionError('Unexpected split acceptance')


def verify():
    move, operations = frames()
    for name, v in [('mixed', 2), ('mixed', -2), ('mixed', 5), ('mixed', '2/3'),
                    ('mixed', -5), ('extra', 1), ('extra', 2), ('extra', -4),
                    ('jordan', None), ('isolated', None)]:
        w = representative(name, v, window=True)
        source = key(name, v)
        for i in range(4):
            edge = move*_columns(w, i)*operations
            if not i:
                _check_lie(edge, 2 if name == 'mixed' else 1)
            actual, square = analyze(edge)
            if name == 'mixed':
                expected_square = 1 if v in (2, -2) else sp.Rational(v)**2-4
            else:
                expected_square = {'extra': -v if v is not None else None, 'jordan': 1,
                                   'isolated': -3}[name]
            assert sp.sqrt(square/expected_square).is_Rational
            expected = key(name, 1/sp.Rational(v) if name == 'extra' and i % 2 else v)
            assert actual == expected
            relation = compare(source, actual)
            assert relation['geometric_isomorphism'] == (source == expected)
            assert not i % 2 or relation['one_shift_isomorphism']
    print('forty shifted comparisons including both frame changes, ten Lie kernels')

    for u, v in [(0, 0), (0, 3), (4, 0), (1, 2), (3, 2), (-3, 4)]:
        w = split_window(*boundary_blocks(sp.Integer(u), sp.Integer(v)))
        actual = recover(move*_columns(w)*operations)
        if u*v:
            expected = key('extra', -sp.Rational(u*v-1, u*v+1)**2)
        else:
            expected = key('jordan') if u or v else key('mixed', 2)
        assert actual == expected
    common = septic_edge([0, 0, 0, 0, 0, 0, 1, 0])
    k = recover(move*common*operations)
    assert k == key('mixed', -2) and summary(k)['components'] == ['mixed', 'septic']
    print('axes, origin, interior and independent input from the septic component')

    for m in (2, -2):
        check_blocks(exceptional_data(m, T)[0])
        w = _exceptional_window(m)
        for val in set(w):
            den = sp.denom(sp.cancel(val))
            assert sp.rem((S*(S-1))**5, den, S) == 0
        for d in (-3, -1, 2):
            e = representative('mixed', m, order_square=d)
            actual, square = analyze(move*e*operations)
            assert actual == key('mixed', m) and sp.sqrt(square/d).is_Rational
    print('two exceptional descent identities and six nonsplit orientation fields')

    _reject(septic_edge([0, 0, 1, 0, 0, 0, 1, 0]))
    _reject(_edge([5, 2, 3, 7, 3]))
    _reject(split_edge(sp.Matrix(4, 4, lambda i, j: (i+2)**j)))
    for f, k in [(mixed_blocks(sp.Integer(7), 1, sp.S.One)[0], key('mixed', '-50/7')),
                 (boundary_blocks(sp.Integer(2), sp.Integer(-2))[0], key('extra', '-25/9'))]:
        assert recover(split_edge(f)) == k
        for i in (0, 2, 7):
            changed = sp.Matrix(f)
            changed[i] += 1
            _reject(move*split_edge(changed)*operations)
    print('nine rejections, including changes retaining the expected Lie dimension')


if __name__ == '__main__':
    verify()
