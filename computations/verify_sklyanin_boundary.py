"""Check nodal equations at order two, conjugate tangents and rational point maps."""

from sympy import I, Matrix, Rational, eye, kronecker_product, symbols

from sklyanin_boundary import Outside, recognize
from sklyanin_model import Model


def twisted(c, t):
    """Q-forms split by i. Real points on the normalization require c=1."""
    if isinstance(t, int):
        t = Rational(t)
    assert c in (-1, 1) and (t*t.conjugate()).expand() == 1 and t != 1
    z = symbols('z')

    def frame(s):
        return Matrix([z+c*z**3, z*z, I*(z-c*z**3), s*z**4+1/s])

    def coeff(col, power):
        return col.applyfunc(lambda x: x.expand().coeff(z, power))

    left, right = frame(Rational(1)), frame(t)
    graph = kronecker_product(left, right)
    columns = [coeff(graph, n) for n in range(9)]
    for j, i in ((1, 3), (2, 4)):
        columns.append(kronecker_product(coeff(left, j), coeff(right, i))
                       + t*kronecker_product(coeff(left, i), coeff(right, j)))
    re, im = Matrix.hstack(*columns).T.as_real_imag()
    r = Matrix.hstack(*re.col_join(im).nullspace()).T
    assert r.shape == (6, 16)
    return r


def check_maps(x, y, a, b, n):
    maps = a.rational_maps(b)
    assert len(maps) == n
    assert len({tuple(l) for l, _ in maps}) == n
    for l, r in maps:
        assert l.det() and r.det()
        assert all(u.is_Rational for u in tuple(l)+tuple(r))
        assert x.col_join(y*kronecker_product(l, r)).rank() == 6
    return maps


def check_order_two():
    # At t=-1 the two reduced vertex conditions on K coincide.
    z = symbols('z')
    p = Matrix([z, z**2, z**3, z**4+1])
    graph = kronecker_product(p, p)
    values = [graph.applyfunc(lambda x: x.expand().coeff(z, i)) for i in range(9)]
    k = Matrix.hstack(*values)
    pairs = [kronecker_product(Matrix([1, 0, -w, 0]), Matrix([1, 0, w, 0])) for w in (1, -1)]
    reduced = k.row_join(Matrix.hstack(*pairs))
    assert k.rank() == 8 and reduced.rank() == 9
    assert reduced.row_join(eye(16)[:, 7]-eye(16)[:, 13]).rank() == 10
    # The original-frame form D*l-B*m adds the missing condition on the excess.
    data = Model(-3, -2, 0)
    r, _ = data.edges
    extra = eye(16)[12, :]-eye(16)[5, :]
    assert r.col_join(extra).rank() == 7
    for u, v in [([0, 0, 1, 0], [0, 1, 0, 0]), ([1, -2, 0, -5], [0, 0, 1, 0])]:
        assert (r.col_join(extra)*kronecker_product(Matrix(u), Matrix(v))).is_zero_matrix
    print('Order two: graph rank 8, reduced rank 9, full rank 10')


def check_models():
    g = Matrix([[1, 2, 0, -1], [0, 1, 2, 1], [2, 3, -1, 1], [3, -2, 1, 0]])
    h = Matrix([[1, 0, 2, 1], [-1, 1, 3, 4], [2, 3, 1, 0], [3, 1, 1, 2]])
    assert g.det() and h.det()
    row = eye(6)
    row[2, 1], row[5, 3] = 5, -7
    for args in [(-3, 2, 2), (-3, -2, 0), (-3, 7, 18), (-27, 10, 28),
                 (-3, Rational(1, 4), Rational(-9, 8)), (0, 1, 1)]:
        model = Model(*args)
        x, y = model.edges
        f = row*x*kronecker_product(g, h)
        a, b, framed = map(recognize, (x, y, f))
        assert a.geometric_key == b.geometric_key == framed.geometric_key
        assert a.rational_period == b.rational_period == framed.rational_period == model.rational_period
        assert a.order == model.record()['indexed_projective_order']
        n, classes = a.rational_counts()
        assert bool(classes) == (model.rational_period == 1)
        check_maps(x, y, a, b, n if model.rational_period == 1 else 0)
        check_maps(f, x, framed, a, n)
        assert a.rational_counts() == framed.rational_counts()
        if model.kind == 'node':
            r = model.multiple_root
            assert Rational(a.record()['square_value_ratio']) == (model.u+2*r)/(model.u-r)
        print(args, a.geometric_key, 'rational group and graded counts', n, classes, flush=True)


def twists():
    for t in (-Rational(1), I, (3+4*I)/5):
        x, y = twisted(1, t), twisted(-1, t)
        a, b = recognize(x), recognize(y)
        assert a.geometric_key == b.geometric_key
        assert a.c*b.c < 0
        assert a.rational_counts() == b.rational_counts() == ((8, 5) if t == -1 else (4, 0))
        for r, u in [(x, a), (y, b)]:
            check_maps(r, r, u, u, u.order)
        check_maps(x, y, a, b, 0)
        print('Twists', a.geometric_key, 'same geometric class, opposite norm signs', flush=True)
    for p in (Model(4, 2, 4), Model(1, 0, 0)):
        try:
            recognize(p.edges[0])
        except Outside:
            continue
        raise AssertionError('Smooth input misidentified as a boundary point')


if __name__ == '__main__':
    assert __debug__
    check_order_two()
    check_models()
    twists()
