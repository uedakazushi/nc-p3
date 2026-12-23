"""Check all projective maps, including conjugate maps without a rational one."""
from itertools import product

from sympy import Matrix, Rational, kronecker_product

from edge_comparison import Edge
from edge_spectrum import Z, _poly
from verify_edge_comparison import columns, two_fields, walsh_maps, walsh_sample
from verify_klein_period_four_center import sample_relations


def twist(a, b):
    """Same geometric Walsh window. Its four changes of frame are diagonal."""
    w = walsh_sample()
    for u, v in product(range(16), repeat=2):
        if w[u, v]:
            indices = (*divmod(u, 4), *divmod(v, 4))
            assert indices[0] ^ indices[1] ^ indices[2] ^ indices[3] == 0
            for s, c in enumerate((a, b)):
                power = sum((i >> s) & 1 for i in indices)//2
                w[u, v] *= c**power
    return columns(w.columnspace()).T


def read_maps(record):
    def poly(v):
        return sum(Rational(c)*Z**j for j, c in enumerate(v))

    f = _poly(poly(record['polynomial']))
    matrices = [Matrix(4, 4, list(map(poly, record[k]))) for k in ('left', 'right')]
    assert record['count'] == f.degree()
    return f, *matrices


def check_pair(r, s, record):
    """Substitute over the full finite algebra. Invertibility is checked by gcd."""
    f, g, h = read_maps(record)
    assert f.gcd(f.diff()).degree() == 0
    for m in (g, h):
        assert f.gcd(_poly(m.det())).degree() == 0
    perp = Matrix.hstack(*s.nullspace())
    image = perp.T*kronecker_product(g, h)*r.T
    assert image.shape == (10, 6)
    assert all(_poly(v).rem(f).is_zero for v in image)
    return f, g, h


def _projective(m):
    return m/next(x for x in m if x)


def check_twist(source, r, a, b, degrees):
    s = twist(a, b)
    target = Edge(s)
    if (a, b) == (30, 210):
        assert target.degree == 1
        print("The target has a rational point pair", flush=True)
    data = source.projective_maps(target)
    assert data.count == 4
    f, g, h = check_pair(r, s, data.record())
    assert sorted(t.degree() for t, e in f.factor_list()[1]) == degrees
    assert g == h and g.is_diagonal() and g[0, 0] == 1
    x, y = g[1, 1], g[2, 2]
    for t in [x*x-a, y*y-b, x*y-g[3, 3]]:
        assert _poly(t).rem(f).is_zero
    # The four sign choices are distinct, also after geometric base change.
    columns4 = [_poly(t).rem(f) for t in (1, x, y, x*y)]
    assert Matrix([[p.nth(k) for p in columns4] for k in range(4)]).det()
    print(a, b, 'degrees', degrees, 'polynomial', f.as_expr(), flush=True)


def main():
    assert __debug__
    w = walsh_sample()
    for rows in sample_relations():
        edge = columns(w.columnspace()).T
        assert edge.rows == 6 and edge.col_join(Matrix([v for _, v in rows])).rank() == 6
        w = Matrix(16, 16, [w[64*(i % 4)+i//4] for i in range(256)])
    print("All four edges agree with the period-four center calculation", flush=True)
    r, s, _, _ = two_fields()
    p, q = Edge(r), Edge(s)
    answer = p.projective_maps(q)
    f, g, h = check_pair(r, s, answer.record())
    predicted = walsh_maps(p, q)
    assert f.degree() == len(f.ground_roots()) == len(predicted) == 4
    for z in f.ground_roots():
        assert (_projective(g.subs(Z, z)), _projective(h.subs(Z, z))) in predicted
    print('All four pairs agree with the independent pencil calculation', flush=True)
    for a, b, degrees in ((1, 1, [1]*4), (2, 1, [2, 2]), (2, 3, [4]), (30, 210, [4])):
        check_twist(p, r, a, b, degrees)


if __name__ == '__main__':
    main()
