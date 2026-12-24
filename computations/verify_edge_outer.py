"""Both descending algebras and least-degree AS windows from rational edges."""
from __future__ import annotations

import argparse
from itertools import product

from flint import fmpq, fmpq_mat, fmpq_poly
from sympy import Matrix, sqrt

from edge_completion import complete, minimum, positive
from edge_corner import multiply, reverse
from edge_field import ONE, Linear, edges_of, top_tests
from edge_outer import centralizer, conic, minimal_window, outer_basis, solve_conic
from edge_sites import section, support
from finite_completion import check_edge, np
from verify_edge_comparison import two_fields
from verify_edge_completion import anisotropic, cyclic
from verify_finite_completion import compare_outer, unpack
from verify_walsh_frame_indices import example, walsh_model


def real_split():
    s = sqrt(3)
    return walsh_model(Matrix([[1082, 425*s, 793], [682, 385*s, 143], [840, 180*s, 780]]), s)


def closure(edge, field, split):
    d = field.degree
    assert len(centralizer(edge, field)) == d
    basis = outer_basis(edge, field)
    assert len(basis) == 16
    # The image after field extension is the full matrix algebra.
    assert not field.kernel(basis, 16)

    def vec(v):
        return [a[t] for a in v for t in range(d)]

    rows = [vec(v) for v in basis]
    assert fmpq_mat(rows).rank() == 16
    rows += [vec(multiply(x, y, field)) for x, y in product(basis, repeat=2)]
    assert fmpq_mat(rows).rank() == 16
    data = conic(edge, basis, field)
    assert split == (len(data) == 1 or solve_conic(*data[2:])[1] is None)


def verify(rows, data, root_square=None):
    field, top = unpack(data)
    edges = edges_of(top, field)
    for edge in (edges[2], reverse(edges[0])):
        closure(edge, field, root_square is None)
    result = minimum(data, window=True)
    out, v = unpack(result)
    assert check_edge(out, edges_of(v, out), rows) and top_tests(v, out)
    assert result['degree'] == out.degree
    if root_square is None:
        assert out.degree == 1 and 'obstruction' not in result
        if 'point' in result:
            a, b = map(fmpq, result['conic'])
            x, y, z = map(fmpq, result['point'])
            assert (x or y or z) and a*x*x+b*y*y == z*z
    else:
        assert data['memberships'] == ['W'] and data['alternation_rank'] == 21
        assert field.degree == 2 and out.q == fmpq_poly([-root_square, 0, 1])
        u = 2*fmpq_poly([0, 1])+field.q[1]
        assert field.times(u, u) == root_square
        v = [a[0]*ONE+a[1]*u for a in v]
        if root_square == 3:
            assert result['obstruction'] == ['residue', '-1', '3', '3']
        else:
            assert result['obstruction'] == ['real', '-1', '-1']
    compare_outer(field, top, v)
    print('Both algebras and 256 entries', field.degree, 'to', out.degree, out.q,
          result.get('obstruction', 'split'), flush=True)


def disjoint(data):
    # A shear of the last slot produces a different quadratic splitting field.
    field, top = unpack(data)
    t = fmpq_poly([0, 1])
    u = 2*t-1
    assert field.times(u, u) == 3
    for j in range(0, 256, 4):
        top[j] += field.times(u, top[j+1])
    out, v, info = minimal_window(field, top)
    assert out.degree == 2 and 'obstruction' in info
    d = -out.q[0]
    assert d != 3 and not any((d/h).numerator.is_square() and (d/h).denominator.is_square()
                               for h in (1, 3))
    # Only this independent comparison uses a compositum. t = sqrt(3)+sqrt(d).
    comp = Linear(t**4-2*(3+d)*t**2+(3-d)**2)
    x = (t+(3-d)*comp.inverse(t))/2
    y = t-x
    assert comp.times(x, x) == 3 and comp.times(y, y) == d
    source = [a[0]*ONE+a[1]*(x+1)/2 for a in top]
    target = [a[0]*ONE+a[1]*y for a in v]
    compare_outer(comp, source, target)
    print('Different quadratic fields, 256 entries agree after base change', flush=True)


def nonsplit(*, exact=False):
    for (rows, original), d in [(example(), -1), (real_split(), 3)]:
        data = complete(rows, window=True, use_places=not exact)
        assert data['geometric_as'] and data['finite']
        factors = support(section(rows)).factors()
        assert sorted(q.degree() for q, e in factors if e == 1) == [2, 2, 8, 8]
        if np is not None and not exact:
            print(data['test'], data.get('prime'), data.get('root'), data.get('direction'))
        field, top = unpack(data)
        u = 2*fmpq_poly([0, 1])+field.q[1]
        assert field.times(u, u) == d
        s = sqrt(d)
        coords = [(int(x.subs(s, 0)), int(x.coeff(s))) for x in original]
        assert all(c+e*s == x for (c, e), x in zip(coords, original, strict=True))
        direct = [c*ONE+e*u for c, e in coords]
        compare_outer(field, direct, top)
        verify(rows, data, d)
        if d == 3:
            assert field.q == fmpq_poly([fmpq(-1, 2), -1, 1])
            disjoint(data)


def split(*, full=False):
    for rows in (*two_fields()[:2], anisotropic(), cyclic()):
        verify(rows, complete(rows, window=True))
    if full:
        rows = cyclic()
        sec = support(section(rows))
        data = positive(rows, sec, sec.factors()[1], window=True)
        assert data['test'] == 'lift' and len(data['modulus']) == 5
        verify(rows, data)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='include the moving quartic mark')
    parser.add_argument('--exact', action='store_true', help='exact centers on the nonsplit examples')
    args = parser.parse_args()
    nonsplit(exact=args.exact)
    split(full=args.full)
