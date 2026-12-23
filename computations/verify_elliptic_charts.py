"""Exact checks for sections/elliptic_charts.tex over both quadratic fields."""
from itertools import product

from flint import fmpq_mat

from elliptic_charts import (chart, compare, field, generator, normalized_frame, root,
                              slot, _cubic_basis, _evaluate, _join, _matrix,
                              _ternary)
from split_inverse import _build, _eye, _same, _tensor


def _rank(a, m):
    """Rank after restriction of scalars to QQ in the basis (1,positive root)."""
    h, w = a.shape
    q = fmpq_mat(2*h, 2*w)
    for i, row in enumerate(a.to_list()):
        for j, x in enumerate(row):
            if x:
                b, t = ([0, 0]+x.to_list())[-2:]
                q[2*i, 2*j], q[2*i+1, 2*j] = t, b
                q[2*i, 2*j+1], q[2*i+1, 2*j+1] = -b, t-(4-m)*b
    r = q.rank()
    assert not r % 2
    return r//2


def _check_relation(r, W):
    x = W.to_list_flat()
    for stride in (16, 4, 1):
        y = [[x[i*16*stride+t*stride+j]
              for i in range(16//stride) for j in range(stride)] for t in range(16)]
        block = _matrix(W.domain, y)
        assert block.rank() == r.hstack(block).rank() == 6


def _apply(x, p):
    for j in range(3):
        x = slot(x, p, j)
    return x


def _cycle(f, d):
    v = f.extract([3*(i % 9)+i//9 for i in range(27)], [0])
    assert _same(f, slot(v, d, 0))


def _ordinary(m, sign):
    k, d, q = field(m), generator(m, sign), root(m, sign)
    if m == 3:
        v = [k.one, k.zero, k.zero]
        r, W, _ = chart(m, sign, v)
        R = _matrix(k, [[0, 0, -1], [1, 0, 0], [0, -1, -q-1], [-q, 0, q+1],
                        [0, 0, 0], [0, -q, 0], [0, 1, -q], [0, -q-1, 0], [0, 0, 1]])
        C = _matrix(k, [[0, 0, 1], [-1, 0, -q-1], [-q, q+1, q+2]])
        assert C.det() == q**2
        assert _same(r.extract([0, 1, 2, 4, 5, 6, 8, 9, 10], range(3)), R*C)
        assert _same(d**3, _eye(3, k).scalarmul(q))
        assert _eye(3, k)[:1, :].vstack(d[:1, :], (d*d)[:1, :]).det() == -q
        _check_relation(r, W)
    else:
        assert _same(d**4, _eye(3, k))
        for w in (k.zero, q+3):
            u, v = q-2, q+1
            r, W, _ = chart(m, sign, (u, v, w))
            _check_relation(r, W)
            e = _build(k, 16, 3, lambda i, j: {
                (5, 0): u*u*v, (0, 0): -k.one, (15, 0): -w, (6, 1): q,
                (9, 1): k.one, (1, 2): q*u, (4, 2): -q*u, (10, 2): k.one
            }.get((i, j), k.zero))
            assert r.hstack(e).rank() == 6
            _cycle(_ternary(m, sign, (u, v, w))[0], d)


def _cubic(sign):
    m = 3
    k, d, q = field(m), generator(m, sign), root(m, sign)
    basis = _cubic_basis(sign)
    for f in basis:
        _cycle(f, d)
        assert _same(_apply(f, d), f)
    cyclic = _eye(3, k)[:1, :].vstack(d[:1, :], (d*d)[:1, :])
    # Polynomial identity homogeneous of degree three in h, linear in a.
    # On h0=1, the triangular grid is unisolvent for total degree <=3.
    for i in range(4):
        for j in range(4-i):
            h = _evaluate(d, (k.one, k.convert(i), k.convert(j)))
            sh = _evaluate(d, (k.one, q*i, q**2*j))
            assert sh.det() == h.det() and h.det()
            t = (h*sh.inv()).scalarmul(h.det())
            for f, a in zip(basis, (_eye(3, k), d, d*d), strict=True):
                data = (a*t)[:1, :]*cyclic.inv()
                b = _ternary(m, sign, data.to_list_flat())[0]
                assert _same(_apply(f, h), b)
                assert _same(_evaluate(d, data.to_list_flat()), a*t)
    print('order three', sign, 'all 30 coefficient tests of cubic equivariance')


def _matrix_units(k):
    for i, j in product(range(4), repeat=2):
        if i == j == 0:
            continue
        yield i, _build(k, 4, 4, lambda a, b: k.one if (a, b) == (i, j) else k.zero)


def _directions(m, sign, split):
    k = field(m)
    one, zero = k.one, k.zero
    p = [one, zero if m == 3 else one, zero if split else one]
    r, W, _ = chart(m, sign, p)
    _check_relation(r, W)
    f = normalized_frame(m, _eye(4, k)[1:, :].to_list_flat())
    dual, ident = r.transpose().nullspace(), _eye(4, k)
    left, right, free, coords, extra = [], [], [], [], [W]

    def vector(t):
        return _matrix(k, [(dual*t).to_list_flat()]).transpose()
    for i, e in _matrix_units(k):
        left.append(vector(_tensor(e, ident)*r))
        right.append(vector(_tensor(ident, e)*r))
        if i:
            free.append(vector(_tensor(f.inv()*e, ident)*r))
        extra.extend([slot(W, e, 2), slot(W, e, 3)])
    for j in (range(1, 3) if m == 3 else range(3)):
        plus, minus = p.copy(), p.copy()
        plus[j] += 2
        minus[j] -= 2
        # Linear in each variable except for the quadratic dependence on u.
        coords.append(vector(chart(m, sign, plus)[0]-chart(m, sign, minus)[0]))
    assert _rank(extra[0].hstack(*extra[1:]), m) == 31
    assert _rank(left[0].hstack(*left[1:], *right), m) == (29 if split else 30)
    if m == 4 and split:
        assert _rank(free[0].hstack(*free[1:], *right, *coords[:2]), m) == 29
    dim = _rank(free[0].hstack(*free[1:], *right, *coords), m)
    assert dim == (29 if m == 3 else 30)
    print('order', m, sign, 'split' if split else 'open',
          'edge', dim, 'window', dim+30)


def _comparison(m, sign):
    k, q = field(m), root(m, sign)
    a, b = k.one, k.zero
    if m == 3:
        d = generator(3, sign)
        src = [a, q+1, q-2]
        h = d+_eye(3, k).scalarmul(q+3)
        sh = d.scalarmul(q)+_eye(3, k).scalarmul(q+3)
        t = _evaluate(d, src)*h*sh.inv()
        basis = _eye(3, k)[:1, :].vstack(d[:1, :], (d*d)[:1, :])
        dst = (t[:1, :]*basis.inv()).to_list_flat()
        assert compare(m, sign, [a, b, b], [b, a, b]) is None
    else:
        src, dst = [a, q+2, q-3], [q-1, (q+2)*(q+1)**4, (q-3)*(q-1)**2]
        assert compare(m, sign, [a, a, a], [a, a, a*2]) is None
        assert compare(m, sign, [a, a, b], [a, a*4, b]) is None
    g = compare(m, sign, src, dst)
    assert g is not None and g.det()
    r, W, _ = chart(m, sign, src, [g]*4)
    s, V, _ = chart(m, sign, dst)
    assert r.hstack(s).rank() == 6 and W.hstack(V).rank() == 1
    step = _join(generator(m, sign), k.one)
    assert _same(g*step, step*g)
    _check_relation(r, W)


if __name__ == '__main__':
    for degree, orientation in product((3, 4), (-1, 1)):
        _ordinary(degree, orientation)
        _comparison(degree, orientation)
        if degree == 3:
            _cubic(orientation)
        else:
            _directions(degree, orientation, False)
        _directions(degree, orientation, True)
