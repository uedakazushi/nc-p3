"""Verify the descended comparison on unmarked rational six-planes."""
from itertools import product

from flint import fmpq_poly
from sympy import Matrix, Rational, eye, kronecker_product, sqrt, zeros

from edge_comparison import Edge, RATIONAL, _inner, _intertwiners
from edge_corner import PAIRS, constraints, dense, equations, multiply, partner, transpose
from edge_field import I, ZERO, sparse
from verify_edge_completion import anisotropic, cyclic, examples
from verify_finite_completion import columns, nodal, walsh_sample


def corner(source, target):
    """At first map identity build all sixteen-output-column and row constraints.

    The unknown psi is a linear operator on matrices, with indices (j,d;b,e).
    For r in the source and s in its annihilator, the image of r tensor s is
    Y_{ij,cd} = sum_{b,e} r_{ib} s_{ce} psi_{jd,be}.
    """
    a = [dense(r) for r in source]
    b = [dense(r) for r in target]
    u = RATIONAL.kernel(a, 16)
    v = RATIONAL.kernel(b, 16)

    def conditions():
        # Y must have image inside the target.
        for x, r in product(v, a):
            left = sparse(multiply(transpose(x), r, RATIONAL))
            for s in u:
                for c, d in PAIRS:
                    yield {64*(jb//4)+16*d+4*(jb % 4)+e: t*s[4*c+e]
                           for jb, t in left.items() for e in I if s[4*c+e]}
        # Y must vanish on the target.
        for y, s in product(b, u):
            right = sparse(multiply(transpose(y), s, RATIONAL))
            for r in a:
                for i, j in PAIRS:
                    yield {64*j+16*(de//4)+4*l+(de % 4): t*r[4*i+l]
                           for de, t in right.items() for l in I if r[4*i+l]}

    return RATIONAL.echelon(conditions())


def check_adjoint():
    c = next(examples())[1]
    for name, r in examples():
        if name not in ('skew 1', 'skew 2', 'thick plane'):
            continue
        m = eye(4)
        m[2, 3] = 3
        s = r*kronecker_product(eye(4), m).T
        system = corner(_inner(r), _inner(s))
        adj = list(kronecker_product(m, m.inv().T))
        assert len(system) == 255
        assert all(not sum((int(adj[j])*w for j, w in row.items()), ZERO) for row in system.values())
        assert len(corner(_inner(r), _inner(c))) == 256


def two_fields():
    r = columns(walsh_sample().columnspace()).T
    a = eye(4)[[2, 3, 0, 1], :]
    a[2, 2] = 3
    b = eye(4)
    b[3, 1] = 1
    return r, r*kronecker_product(a, b).T, a, b


def _as_matrix(v):
    return Matrix(4, 4, [Rational(str(x[0])) for x in v])


def _reduced(v):
    return v/next(c for c in v if c)


def walsh_maps(source, target):
    """Find all four geometric maps via the four-dimensional linear kernel."""
    l, r = [_intertwiners(source.matrices(i), target.matrices(i), RATIONAL) for i in (1, 2)]
    assert (len(l), len(r)) == (4, 4)
    forms = constraints(source.inner, target.inner, RATIONAL)
    t = [equations(g, forms, RATIONAL) for g in l]
    m = Matrix([[Rational(str(sum((x*y for x, y in zip(t[i][k], v)), ZERO)[0]))
                 for i in I for v in r] for k in range(60)])
    assert m.rank() == 12
    ker = [v.reshape(4, 4) for v in m.nullspace()]

    def evaluate(x):
        return Matrix.hstack(*[v*Matrix(x) for v in ker])

    a = evaluate([1, 2, 4, 8])
    assert a.det()
    end = a.inv()*evaluate([1, 2, 3, 4])
    assert set(end.eigenvals()) == {0, Rational(2, 5), Rational(4, 9), Rational(2, 3)}

    def as_map(vec, basis):
        return _reduced(sum((c*_as_matrix(x) for c, x in zip(vec, basis)), zeros(4)))

    maps = []
    for _, _, (v,) in end.eigenvects():
        p = sum((c*w for c, w in zip(v, ker)), zeros(4))
        assert p.rank() == 1
        g, h = as_map(p.columnspace()[0], l), as_map(p.rowspace()[0], r)
        assert g.det() and h.det()
        fg = [fmpq_poly(int(x.p))/int(x.q) for x in g]
        other = partner(fg, forms, RATIONAL)
        assert other is not None and _reduced(_as_matrix(other)) == h
        maps.append((g, h))
    assert len(maps) == 4
    return maps


def main():
    assert __debug__
    check_adjoint()
    print('Linear operators on matrices: ranks 255 and 256', flush=True)
    r, s, a, b = two_fields()
    p, q = Edge(r), Edge(s)
    for x, d in ((p, 30), (q, 210)):
        c0, c1, c2 = map(lambda t: Rational(str(t)), x.field.q)
        assert sqrt((c1*c1-4*c0*c2)/d).is_Rational
        assert x.minimum_period() == 4 and len({x.signature(i) for i in I}) == 4
    assert p.isomorphic(q) and q.isomorphic(p)
    maps = walsh_maps(p, q)
    assert (_reduced(a), _reduced(b)) in maps
    for g, h in maps:
        moved = r*kronecker_product(g, h).T
        assert moved.col_join(s).rank() == 6
    print('Walsh: two quadratic fields, four rational maps, period four', flush=True)
    nodal_edge = Edge(columns(nodal(-2).columnspace()).T)
    assert nodal_edge.minimum_period() == 2 and not p.isomorphic(nodal_edge)
    for name, rows in [*examples(), ('anisotropic', anisotropic()), ('cyclic', cyclic())]:
        x = Edge(rows)
        assert x.minimum_period() == 1
        assert all(x.signature(i) == x.signature(0) for i in I)
        print(name, 'orbit dimension', x.dimension, 'degree', x.degree, flush=True)


if __name__ == '__main__':
    main()
