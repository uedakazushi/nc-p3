"""Odd-shift maps, checked using rational cuts and split nodal normalizations."""
from sympy import Matrix, Poly, Rational, cancel, eye, invert, kronecker_product, rem, sqrt

from edge_comparison import Edge, RATIONAL, _inner
from edge_corner import constraints, partner, reverse
from edge_field import Linear, ONE, ZERO
from edge_odd import graded_relations, inverse
from edge_spectrum import Z
from nodal_shifts import equation, matrices, parameters
from verify_edge_comparison import two_fields
from verify_edge_completion import anisotropic
from verify_edge_shifts import changed, nodal_edges, walsh_edges
from verify_edge_spectrum import twist
from verify_finite_completion import single_site
from verify_nodal_quartic_orbits import frame


def expr(f):
    return sum((Rational(str(x))*Z**i for i, x in enumerate(f)), Z*0)


def projective(m):
    return tuple(m/next(x for x in m if x))


def roots(out):
    """All projective matrices, for a polynomial known to split over QQ."""
    result = set()
    for factor, e in out.polynomial.factor()[1]:
        assert factor.degree() == e == 1
        t = -factor[0]/factor[1]
        matrix = Matrix(4, 4, [Rational(str(x(t))) for x in out.matrix])
        assert matrix.det()
        result.add(projective(matrix))
    assert len(result) == out.count
    return result


def verify_walsh():
    r, s, _, _ = two_fields()
    cuts = list(walsh_edges())
    assert cuts[0] == r
    source = Edge(s)
    twists = [(a, b, Edge(twist(a, b))) for a, b in [(2, 3), (30, 210)]]
    for j in (1, 3):
        target = Edge(cuts[4-j])
        assert source.degree == target.degree == 2
        p, q = source.field.q, target.field.q
        a, b = [Rational(str(f[1]**2-4*f[0])) for f in (p, q)]
        assert (a/b).is_positive and not sqrt(a/b).is_Rational
        out = source.neighbor_maps(target, j)
        assert out.count == 4 and not source.neighbor_maps(target, 4-j).count
        values = roots(out)
        inv = roots(target.neighbor_maps(source, 4-j))
        assert {projective(Matrix(4, 4, m).inv()) for m in values} == inv
        # From the original tensor the target shifted cut is exactly r.
        # Recover the second map independently of the field calculation.
        u, v = _inner(s), _inner(r)
        if j == 3:
            u, v = reverse(u), reverse(v)
        for data in values:
            g = Matrix(4, 4, data)
            h = partner([ONE*int(x.p)/int(x.q) for x in g], constraints(u, v, RATIONAL), RATIONAL)
            assert h is not None
            h = Matrix(4, 4, [Rational(str(x[0])) for x in h])
            g, h = (g, h) if j == 1 else (h, g)
            assert g.det()*h.det() and (s*kronecker_product(g, h).T).col_join(r).rank() == 6
        print('Walsh', j, 'field discriminants', a, b, 'rational maps', out.count, flush=True)
        for a, b, t in twists:
            twist_maps = t.neighbor_maps(target, j)
            f, m = twist_maps.polynomial, twist_maps.matrix
            assert f.degree() == 4 and len(f.factor()[1]) == 1
            assert all(not x for i, x in enumerate(m) if i % 5)
            one, u, _ = m[0].xgcd(f)
            assert one == ONE
            x, y, z = [m[i]*u % f for i in (5, 10, 15)]
            assert not (a*x*x-1) % f and not (b*y*y-1) % f and not (x*y-z) % f
            # Since the diagonal tensor change takes the twist to the original
            # four-tensor, also test its action on the raw six-plane.
            g = Matrix.diag(1, expr(x), expr(y), expr(z))
            test = twist(a, b)*kronecker_product(g, g).T*Matrix.hstack(*r.nullspace())
            assert all(not rem(v, expr(f), Z) for v in test)
            print('Twisted', a, b, 'offset', j, 'quartic field', flush=True)


def verify_nodal():
    a = parameters((4, 1, 3))
    x = Edge(frame(*a))
    l, r = eye(4), eye(4)
    l[1, 2], r[0, 3] = -1, 2
    for reverse_branches, b in enumerate([parameters((4, 6, '1/2')), parameters(('1/4', '1/32', '3/8'))]):
        target = frame(*b)
        y = Edge(changed(target))
        for j in (1, 3):
            out = x.neighbor_maps(y, j)
            assert out.count == 2
            p = expr(out.polynomial)
            assert Poly(p, Z).is_irreducible
            m = (r if j == 1 else l).inv()*Matrix(4, 4, list(map(expr, out.matrix)))
            scale = invert(m[0, 0], p, Z)
            m = m.applyfunc(lambda x: rem(x*scale, p, Z))
            # Read z in the source slot from the two monomial matrices.
            if reverse_branches:
                z = m[1, 3] if j == 1 else -a[0]*b[0]*m[1, 3]
            else:
                z = m[1, 1] if j == 1 else -b[0]*m[1, 1]
            assert Poly(z, Z).degree() == 1
            f = equation(a, b, j, reverse_branches)
            assert f.degree() == 2 and not rem(f.as_expr().subs(Z, z), p, Z)
            expected = matrices(a[0], b[0], j, reverse_branches, z)[int(j == 3)]
            assert all(not rem(cancel(v), p, Z) for v in m*expected[0, 0]-expected)
            print('Nodal', 'exchange' if reverse_branches else 'preserve', j, f.as_expr(), flush=True)


def verify_symmetric():
    r = single_site()
    s = changed(r)
    x, y = Edge(r), Edge(s)
    a, b = eye(4), eye(4)
    a[1, 2], b[0, 3] = -1, 2
    for j in (1, 3):
        out = x.neighbor_maps(y, j)
        assert out.count == 5 and sorted(g.degree() for g, _ in out.polynomial.factor()[1]) == [1, 4]
        m = (b if j == 1 else a).inv()*Matrix(4, 4, list(map(expr, out.matrix)))
        f = expr(out.polynomial)
        assert invert(m.det(), f, Z)
        perp = Matrix.hstack(*r.nullspace())
        assert all(not rem(v, f, Z) for v in r*kronecker_product(m, m).T*perp)
        print('Symmetric', j, 'field degrees 1 4', flush=True)


def verify_lifts():
    x = Edge(list(nodal_edges())[2])
    for j in (1, 3):
        out = x.neighbor_maps(x, j)
        q, m = out.polynomial, out.matrix
        assert q.degree() == 2 and len(q.factor()[1]) == 1
        g = m if j == 1 else inverse(m, q)
        rows = graded_relations(x.inner, out)
        assert len(rows) == 6 and all(len(r) == 16 for r in rows)
        field = Linear(q)
        for r, target in zip(rows, x.inner, strict=True):
            for a in range(4):
                for b in range(4):
                    image = sum((g[4*b+k]*r[4*a+k] for k in range(4)), ZERO) % q
                    assert image == target.get(4*a+b, ZERO)
        # Both shifts, read forward, recover the same two square-root parameters.
        z = g[5]*field.inverse(g[0]) % q
        assert z.degree() == 1 and not (z*z-2) % q
        assert all(not (v-g[0]*z**(i//5)) % q if i % 5 == 0 else not v
                   for i, v in enumerate(g))

        def triples():
            for r in rows:
                for a in range(4):
                    yield {16*a+i: v for i, v in enumerate(r) if v}
                    yield {4*i+a: v for i, v in enumerate(r) if v}

        assert len(field.echelon(triples())) == 44
        print('Ordinary presentations', j, 'two roots, cubic rank 44', flush=True)


if __name__ == '__main__':
    assert __debug__
    verify_nodal()
    verify_walsh()
    verify_symmetric()
    verify_lifts()
    x = Edge(anisotropic())
    assert x.neighbor_maps(x, 1) is None and x.neighbor_maps(x, 3) is None
    print('Positive dimension', flush=True)
