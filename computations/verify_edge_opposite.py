"""Independently recover the first matrix, its partner and the original equations."""
from __future__ import annotations

from flint import fmpq_mat, fmpq_poly
from sympy import Integer

from edge_adjoint import _root
from edge_comparison import Edge, RATIONAL, _inner, _intertwiners
from edge_corner import ID, constraints, multiply, partner, reverse
from edge_field import Linear, ONE, ZERO, sparse
from edge_odd import inverse
from edge_opposite import two_relations
from verify_edge_adjoint import _check, polygon
from verify_edge_comparison import two_fields
from verify_edge_outer import example, real_split
from verify_edge_shifts import nodal_edges, walsh_edges
from verify_edge_spectrum import twist
from verify_nodal_quartic_orbits import frame

T = fmpq_poly([0, 1])


def _check_pair(x, source, target, field):
    h = partner(x, constraints(source, target, field), field)
    assert h is not None
    _check(x, h, source, target, field)
    return h


def _compose(p, v, field):
    y = ZERO
    for c in reversed(p.coeffs()):
        y = field.times(y, v)+c*ONE
    return y


def _recover(a, t, basis, field):
    assert not _compose(a.polynomial, t, field)
    images = [[_compose(x, t, field) for x in row] for row in a.images]
    line, = _intertwiners(images, basis, field)
    inv = inverse(line, field.q)
    assert [multiply(multiply(inv, d, field), line, field) for d in basis] == images
    return line


def _basis(target, cuts, data):
    # Identify the completion's two outer positions with the original rational cuts.
    k = target.field
    u = _check_pair(ID, _inner(cuts[3]), target.edges[2], k)
    v = _check_pair(ID, reverse(_inner(cuts[1])), reverse(target.edges[0]), k)
    _check(u, v, _inner(cuts[0]), data.target, k)
    inv = inverse(u, k.q)
    basis = [multiply(multiply(inv, d, k), u, k) for d in data.basis]
    assert all(x.degree() <= 0 for m in basis for x in m)
    assert fmpq_mat([[x[0] for x in m] for m in basis]).rank() == 16
    return basis


def walsh():
    cuts = list(walsh_edges())
    target = Edge(cuts[2])
    r, s, _, _ = two_fields()
    assert r == cuts[0]
    source = Edge(s)
    q = target.field.q
    assert q.degree() == source.degree == 2
    assert _root(30*ONE, target.field) and not _root(210*ONE, target.field)
    assert _root(210*ONE, source.field) and not _root(30*ONE, source.field)
    assert not source.opposite_maps(source).count
    assert source.period_degrees() == [None, None, 1]
    a = source.opposite_maps(target)
    assert a.count == 4 and len(a.polynomial.roots()) == 4
    basis = _basis(target, cuts, a)
    for t, _ in a.polynomial.roots():
        g = _recover(a, t*ONE, basis, RATIONAL)
        _check_pair(g, source.inner, _inner(r), RATIONAL)
    print('Distinct quadratic point fields, four rational opposite maps', flush=True)
    for u, v in [(2, 3), (30, 210)]:
        source = Edge(twist(u, v))
        a = source.opposite_maps(target)
        assert a.count == 4 and len(a.polynomial.factor()[1]) == 1
        field = Linear(a.polynomial)
        g = _recover(a, T, _basis(target, cuts, a), field)
        _check_pair(g, source.inner, _inner(r), field)
        assert all(not x for i, x in enumerate(g) if i % 5)
        x, y, z = [field.times(g[i], field.inverse(g[0])) for i in (5, 10, 15)]
        assert field.times(x, x)*u == ONE and field.times(y, y)*v == ONE
        assert field.times(x, y) == z
        print('Opposite maps in the biquadratic field', u, v, flush=True)


def nonsplit():
    for case in [example, real_split]:
        e = Edge(case()[0])
        a = e.opposite_maps(e)
        rows = two_relations(e, a)
        assert e.period_degrees(opposite=a) == [None, 2, 2]
        factors = a.polynomial.factor()[1]
        assert a.count == 16 and len(factors) == 8
        for p, exponent in factors:
            assert p.degree() == 2 and exponent == 1
            p = p/p[2]
            d = _root((p[1]**2-4*p[0])*ONE, e.field)
            assert d is not None and d.degree() == 1
            for sign in (-1, 1):
                t = (sign*d-p[1])/2
                g = _recover(a, t, a.basis, e.field)
                _check_pair(g, e.inner, e.edges[3], e.field)
                second = [sparse(_compose(x, t, e.field) for x in row) for row in rows]
                assert len(e.field.echelon(second)) == 6
                _check(ID, g, second, e.edges[2], e.field)
        print('Eight conjugate pairs, both roots checked for each factor', e.field.q, flush=True)


def split():
    for rows, count in [(next(nodal_edges()), 2), (polygon(-4, None, 8), 8)]:
        e = Edge(rows)
        a = e.opposite_maps(e)
        assert a.count == len(a.polynomial.roots()) == count
        rows = two_relations(e, a)
        for t, _ in a.polynomial.roots():
            g = [ONE*x(t) for x in a.matrix]
            _check_pair(g, e.inner, a.target, RATIONAL)
            second = [sparse(ONE*x(t) for x in row) for row in rows]
            assert len(RATIONAL.echelon(second)) == 6
            _check(ID, g, second, e.edges[2], RATIONAL)
        print('Split positions', count, flush=True)


def degrees():
    for d, values in [(2, [4, 2, 1]), (4, [2, 1, 1]), (16, [1, 1, 1])]:
        e = Edge(frame(Integer(d), 0, 0))
        assert e.minimum_period() == 1
        assert e.period_degrees() == values
        print('Nodal', d, 'minimum degrees', values, flush=True)


if __name__ == '__main__':
    assert __debug__
    walsh()
    nonsplit()
    split()
    degrees()
