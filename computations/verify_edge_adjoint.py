"""Trace adjoints, Walsh comparison fields and the stable polygon charts."""
from __future__ import annotations

from flint import fmpq_mat, fmpq_poly
from sympy import S, eye

from edge_adjoint import operator, signed_pairs
from edge_comparison import Edge, _intertwiners
from edge_corner import PAIRS, dense, multiply, transpose
from edge_field import ONE, ZERO, sparse
from edge_odd import inverse
from edge_outer import outer_basis
from verify_edge_outer import example, real_split
from verify_edge_shifts import changed
from verify_walsh_frame_indices import H, action


def _normalize(a, field):
    unit = field.inverse(next(x for x in a if x))
    return tuple(str(field.times(unit, x)) for x in a)


def _check(g, h, source, target, field):
    """Substitute into all six relations without using the partner equations."""
    moved = [multiply(multiply(g, dense(r), field), transpose(h), field) for r in source]
    assert len(field.echelon(target+list(map(sparse, moved)))) == 6


def _conjugates(e, pairs):
    field = e.field
    basis = outer_basis(e.edges[2], field)
    values = []
    for g, h in pairs:
        inv = inverse(g, field.q)
        row = [x for a in basis for x in multiply(multiply(inv, a, field), g, field)]
        values.append(row)
    assert len(values) == 16

    def bar(x):
        return x[0]*ONE-x[1]*fmpq_poly([field.q[1], 1])

    for i, row in enumerate(values):
        assert values.count(row) == 1
        j = values.index(list(map(bar, row)))
        assert i != j and row == list(map(bar, values[j]))


def _walsh(rows):
    e = Edge(rows)
    assert e.dimension == 30 and e.degree == 2
    assert all(len(x) == 16 for x in e._spaces(e))
    t = fmpq_mat([[x[0] for x in row] for row in operator(e, 1)])
    assert len(t.charpoly().roots()) == 16
    trace = fmpq_mat([[int(i == l and j == k) for k, l in PAIRS] for i, j in PAIRS])
    assert t.transpose()*trace == trace*t
    assert e.minimum_period() == 2
    assert e.projective_maps(e).count == 16
    field = e.field
    u = 2*fmpq_poly([0, 1])+field.q[1]
    # In the original coordinates the four full input transformations are
    # the two copies of [[1,1],[sqrt(d),-sqrt(d)]] on slots 1 and 2.
    frame = [ZERO]*16
    for i in (0, 10):
        frame[i], frame[i+1], frame[i+4], frame[i+5] = ONE, ONE, u, -u
    back = inverse(frame, field.q)
    predicted = set()
    for x, z in H:
        def conjugate(s):
            a = [int(v)*ONE for v in action(x, z, s)]
            return _normalize(multiply(multiply(frame, a, field), back, field), field)
        predicted.add((conjugate(1), conjugate(2)))
    for i in (1, 2, 3):
        space = _intertwiners(e.matrices(1), e.matrices(i), field)
        pairs = signed_pairs(operator(e, 1), operator(e, i), e.inner, e.edges[i], space, field)
        assert pairs is not None and len(pairs) == (0 if i == 2 else 16)
        for g, h in pairs:
            _check(g, h, e.inner, e.edges[i], field)
        if i == 1:
            assert {(_normalize(g, field), _normalize(h, field)) for g, h in pairs} == predicted
        if i == 3:
            assert len({_normalize(g, field) for g, h in pairs}) == 16
            _conjugates(e, pairs)
    other = Edge(changed(rows))
    assert e.matching_shifts(other) == [0, 2]
    assert e.projective_maps(other).count == 16
    print('Walsh', field.q, 'simple roots 16, offsets 0 2, counts 16 0 16', flush=True)


def polygon(d, m, n):
    """Section on stable polygons in elliptic-equivalences. None denotes infinity."""
    d = S(d)
    e = eye(16)
    xz, yy, ww, zx, yw, wy, xy, yx, zw, wz, xw, wx, yz, zy = [
        e[i, :] for i in (2, 5, 15, 8, 7, 13, 1, 4, 11, 14, 3, 12, 6, 9)]
    a, b = xz, zx
    if m is not None:
        a, b = a-yy-ww, b-yy-d**2*ww
    p, l, r, t = xy-yx, zw-wz, xw-wx/d**2, yz-zy
    return e.vstack(a+b/d, yw+wy/d, p+d*l, r-t/d, a-b/d+(m if m is not None else 1)*(yw-wy/d),
                    r+t/d if n is None else p-d*l+n*(r+t/d))


def polygons():
    # d, m, n, period, group order, marked rational lifts, graded classes.
    for d, m, n, period, order, lifts, count in [
            (-4, 3, 8, 1, 4, 4, 4), (-4, 3, 2, 2, 4, 0, 0),
            (-4, None, 2, 1, 4, 4, 4), (-4, None, 8, 1, 8, 8, 8),
            (4, None, 8, 1, 8, 4, 4)]:
        e = Edge(polygon(d, m, n))
        assert not e.finite and e.dimension == 30 and e.degree == 1
        assert e.minimum_period() == period and e._group.count == order
        sh = e.neighbor_maps(e)
        assert sh.count == (order if period == 1 else 0)
        assert len(sh.polynomial.roots()) == lifts
        if sh.count:
            data = e._classes(sh)
            assert data['count'] == count
            assert all(f['degree'] == 1 for f in data['families'])
            assert sum(f['minimum_lift_degree'] == 2 for f in data['families']) == (2 if d == 4 else 0)
            print('Graded fields', [(f['degree'], f['minimum_lift_degree'], f['orbit_size'])
                                    for f in data['families']], flush=True)
        print('Polygon', d, m, n, 'period', period, 'group', order, 'lifts', lifts,
              'classes', count, flush=True)


if __name__ == '__main__':
    assert __debug__
    _walsh(example()[0])
    _walsh(real_split()[0])
    polygons()
