"""Symbolic checks on all three components H_6, X_6, Eq_5 and the two X_6 limits."""
from functools import lru_cache

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from component_charts import edge_ranks, row_rank, tangent_and_orbit
from finite_rank_recognition import recognize
from split_representatives import (I, J, K, S, SWAP, T, X, Z, _modulo, boundary_blocks,
                                   chart, edge_chart, extra_data, isolated_data,
                                   mixed_blocks, mixed_data, ordered_edge, regular_window,
                                   representative, split_edge, split_window)
from verify_isolated_split_component import exceptional_maps, polynomials, spectrum_at
from verify_split_inverse_windows import bell, cut
from verify_split_simple_surface import D0, EXTRA
from verify_split_spectral_line import multiply


def equal(x, y, reduce=sp.cancel):
    diff = x-y
    if isinstance(diff, sp.MatrixBase):
        for v in diff:
            assert reduce(v) == 0, v
    else:
        assert reduce(diff) == 0, diff


def check_blocks(blocks, reduce=sp.cancel):
    f, r, d, *inverse = blocks
    p = inverse[0] if inverse else f.inv()
    equal(p*f, sp.eye(4), reduce)
    # The Schur identity on the second cut, with columns in reverse order.
    a = Matrix(4, 4, lambda i, j: p[2*(j//2)+i//2, 2*(i % 2)+j % 2])
    b = Matrix(4, 4, lambda i, j: f[2*(i//2)+j//2, 2*(j % 2)+i % 2])
    equal(a*kron(I, d.inv())*b, kron(I, r), reduce)
    w = split_window(*blocks)
    pivots = [0, 10, 2, 3, 6, 7]
    equal(w, split_edge(f)*w[pivots, :], reduce)
    return tuple(sp.factor(reduce(x.det())) for x in (f, r, d))


def verify_mixed():
    v, c = sp.symbols('v c', nonzero=True)
    q = v**2
    vec = Matrix([[v, -v], [1, 1]])
    a, m = Matrix([[0, q], [1, 0]]), Matrix([[q, c], [c, 1]])
    equal(a*vec, vec*(v*Z))
    equal(vec*sp.diag(1+c/v, 1-c/v)*vec.T/2, m)
    equal(m*a.T, a*m)
    y = -q-1/q
    equal((y+2)/(y-2), ((q-1)/(q+1))**2)
    for q in (sp.S.One, -sp.S.One):
        assert check_blocks(mixed_blocks(q, 0, sp.S.One)) == (-q**3, q, -1/q)
    dets = check_blocks(mixed_data(T)[0])
    print('mixed: determinants', dets)


def original_operator(maps, spectrum):
    """Normalize the two pure lines of the original Bell representative."""
    p = cut(bell(spectrum), 0)
    return K*kron(maps[0].inv(), I)*p.inv()*kron(I, maps[1].T)


def operator(a, b, d, scale):
    return kron(a, I)+kron(I, b)+(kron(a, b)-scale*sp.eye(4))*d


def check_form(op, a, b, d, alpha, beta):
    equal(a*a, alpha*I)
    equal(b*b, beta*I)
    equal(d*d, sp.eye(4)/alpha)
    # Tensor rank one, and anticommutation with both traceless factors.
    flat = Matrix(4, 4, lambda i, j: d[2*(i//2)+j//2, 2*(i % 2)+j % 2])
    i, j = divmod(next(k for k, x in enumerate(flat) if x), 4)
    equal(flat*flat[i, j], flat[:, j]*flat[i, :])
    for m in (kron(a, I), kron(I, b)):
        equal(m*d, -d*m)
    equal(op, operator(a, b, d, alpha))
    equal(op*op, 2*(alpha+beta)*sp.eye(4))


def verify_extra():
    x = sp.Symbol('x', nonzero=True)
    v = sp.I/x
    old = original_operator(multiply(EXTRA, D0), [sp.S.One, 1/x, sp.I, v])
    check_form(4*old/(1-sp.I), -sp.I*(x+1)*J, (x-1)*J, kron(X, Z)/(x+1),
               (x+1)**2, -(x-1)**2)
    ratio = -(x-1)**2/(x+1)**2
    equal(((ratio-1)/(ratio+1))**2, -((v-1/v)/2)**2)
    t = T
    alpha, beta = 1/(1+t), 1/(1-t)
    a, b = Matrix([[0, alpha], [1, 0]]), Matrix([[0, beta], [1, 0]])
    d = (1-t*t)/t*kron((I+a)*Z, b*(I+b)*Z)
    blocks = extra_data(t)[0]
    check_form((1+beta/alpha)*K*blocks[0], a, b, d, alpha, beta)
    print('extra: determinants', check_blocks(blocks))
    u, v = sp.symbols('u v')
    blocks = boundary_blocks(u, v)
    check_form(K*blocks[0], Z, Matrix([[0, v], [u, 0]]), kron(X, Z), 1, u*v)
    print('boundary: determinants', check_blocks(blocks))


def verify_isolated():
    d, polynomial = polynomials()

    @lru_cache(None)
    def rem(x):
        return sp.rem(x, polynomial, d, domain=sp.QQ_I)

    def reduce(x):
        a, b = sp.fraction(sp.cancel(x))
        return rem(a*sp.invert(b, polynomial, d, domain=sp.QQ_I))

    def left(g):
        return Matrix(2, 2, lambda i, j: sum(g[2*i+k, 2*j+k] for k in range(2))/2)-I

    def right(g):
        return left(SWAP*g*SWAP)

    def check(g, h, red):
        def rem_matrix(x):
            return x.applyfunc(red)

        equal(g.trace(), 4, red)
        g2 = rem_matrix(g*g)
        inverse = rem_matrix(-(g2*g-4*g2-64*sp.eye(4))/16)
        equal(g*inverse, 16*sp.eye(4), red)
        equal(inverse.trace(), 4, red)
        a, c, b, e = left(g), left(inverse), right(inverse), right(g)

        def basis(a, c, h):
            equal(a*a, (3-2*h)*I, red)
            equal(c*c, (3+2*h)*I, red)
            equal((a*c).trace(), 6, red)
            return (I, a, c, rem_matrix(a*c)-3*I)

        p, q = basis(a, c, h), basis(b, e, -h)
        matrix = Matrix(4, 4, lambda i, j: red((g*kron(p[i], q[j])).trace()/4))
        expected = Matrix([[1, 3, 3-2*h, 0], [3-2*h, 4*h+3, 2*h+3, 0],
                           [3, 2*h-9, 4*h+3, -12], [0, 12, 0, -12*h]])
        equal(matrix, expected, red)

    h = (d**5-d**4+2*d**3-8*d**2+5*d-1)/2
    equal(h*h, -3, rem)
    original = original_operator(exceptional_maps()[1], spectrum_at(d)).applyfunc(reduce)
    equal(original.trace(), -sp.I/2, rem)
    check((8*sp.I*original).applyfunc(rem), h, rem)
    blocks = isolated_data(T)[0]
    check(4*K*blocks[0], T, _modulo)
    print('isolated: two trace tables and determinants', check_blocks(blocks, _modulo))


def verify_edges():
    for name, rows in [('mixed', [1, 2, 3, 6, 7, 10]), ('extra', [0, 1, 2, 3, 5, 7])]:
        w = regular_window(name)
        e = ordered_edge(name)
        assert e[rows, :] == sp.eye(6)
        equal(w, e*w[rows, :])
        for coefficient in set(w):
            den = sp.denom(sp.cancel(coefficient))
            assert sp.rem((S*(S-1))**3, den, S) == 0

    for name, dim, degree in [('mixed', 29, 16), ('extra', 30, 19), ('isolated', 29, 12)]:
        params, matrix, bound = edge_chart(name)
        assert (len(params), bound) == (dim, degree)
        c = chart(name)
        assert edge_ranks(c) == (dim-len(c.base), dim)
        values = {x: c.base.get(x, 0) for x in params}
        m = matrix.xreplace(values)
        assert m.rank() == 6
        dual = Matrix.hstack(*m.T.nullspace()).T
        assert row_rank([tuple(dual*matrix.diff(x).xreplace(values)) for x in params]) == dim
        print(name, 'variables and differential rank', dim, 'Pluecker bound', degree)


def verify_examples():
    examples = [('mixed', 6, 59, 58), ('mixed', 2, 61, 58), ('mixed', -2, 66, 58),
                ('extra', -2, 60, 59), ('extra', 1, 60, 59), ('jordan', None, 60, 59),
                ('isolated', None, 59, 59)]
    for name, value, tangent, orbit in examples:
        w = representative(name, value, window=True)
        assert recognize(w, as_only=True) is True
        assert tangent_and_orbit(w) == (tangent, orbit)
    for u, v, tangent, orbit in [(0, 0, 61, 58), (1, 0, 60, 59),
                                  (0, 1, 60, 59), (1, 2, 60, 59)]:
        w = split_window(*boundary_blocks(sp.Integer(u), sp.Integer(v)))
        assert tangent_and_orbit(w) == (tangent, orbit)
    print('seven rational windows, both axes, origin and interior of the boundary chart')


def verify():
    verify_mixed()
    verify_extra()
    verify_isolated()
    verify_edges()
    verify_examples()


if __name__ == '__main__':
    verify()
