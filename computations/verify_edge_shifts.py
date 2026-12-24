"""Recover the relative origins from two independent, unmarked relation spaces."""
from sympy import Integer, Matrix, Rational, eye, kronecker_product

from edge_comparison import Edge
from verify_finite_completion import columns, walsh_sample
from verify_nodal_quartic_orbits import frame


def nodal_edges():
    """In C_- use D=4, so the shifted parameters are (2c,b/2)."""
    d = Integer(4)
    for b, c in [(1, 3), (6, Rational(1, 2)), (2, 1), (1, 0), (2, 3)]:
        yield frame(d, b, c)


def walsh_edges():
    # All four cuts are rational. Do not give the tensor to Edge.
    m = walsh_sample()
    for _ in range(4):
        yield columns(m.columnspace()).T
        m = Matrix(16, 16, lambda i, j: m[4*(j % 4)+i//4, 4*(i % 4)+j//4])


def changed(rows):
    g, h, r = eye(4), eye(4), eye(6)
    g[1, 2], h[0, 3], r[1, 4] = -1, 2, 3
    return r*rows*kronecker_product(g, h).T


def check(x, y, offsets):
    a, b = x.matching_shifts(y), y.matching_shifts(x)
    print(x.degree, y.degree, a, b, flush=True)
    assert a == offsets and b == sorted(-i % 4 for i in offsets)
    assert x.isomorphic(y) == (0 in offsets)
    if offsets:
        assert x.minimum_period() == y.minimum_period() == 4//len(offsets)


def main():
    assert __debug__
    r, s, f, g, h = nodal_edges()
    p, q = Edge(r), Edge(changed(s))
    print('Negative, integral nodal quartics', flush=True)
    check(p, q, [1, 3])
    check(p, Edge(changed(r)), [0, 2])
    check(Edge(f), Edge(changed(f)), [0, 1, 2, 3])
    exceptional = Edge(frame(Integer(4), 0, 0))
    assert all(len(v) == 16 for v in exceptional._spaces(exceptional))
    assert not exceptional._fixed_frame(1)
    check(exceptional, exceptional, [0, 1, 2, 3])
    for t in (g, h):
        check(p, Edge(t), [])

    print('Walsh, four distinct origins', flush=True)
    a, *rest = walsh_edges()
    p = Edge(a)
    assert p.degree == 2
    for i, rows in enumerate(rest, 1):
        check(p, Edge(rows), [4-i])
    check(p, q, [])


if __name__ == '__main__':
    main()
