"""Exact tables of cubic equations, linear syzygies and inverse witnesses."""
from itertools import combinations, product
from math import prod

from elliptic_charts import (chart, field, generator, root, slot, _cubic_basis,
                              _join, _matrix)
from elliptic_inverse import (first_shift, isomorphism, nakayama, recover, _center,
                              _cols, _minors, _mon, _mult, _stack, _syzygies)
from split_inverse import _eye, _same, _tensor


def _evaluations(r, m, q, w):
    """Compare all 15 maximal minors with direct, independent evaluations."""
    k = r.domain
    monomials = _mon(4, 4)
    minors = _minors([r[4*i:4*i+4, :] for i in range(4)], 4)
    basis, values = [], []
    for mon in monomials:
        point = [mon.count(i) for i in range(4)]
        x, y, t, z = point
        if m == 3:
            rows = [[-q*y, x, 0, 0], [t, -(q+1)*t, -x-q*y, 0],
                    [(q+1)*y-x-q*t, 0, t-(q+1)*x, 0]]
        else:
            rows = [[-x, y, 0, -w*z], [0, t, q*y, 0], [-q*y, q*x, t, 0]]
        rows.extend([[-z, 0, 0, x], [0, -z, 0, y], [0, 0, -z, t]])
        M = _matrix(k, rows)
        values.append([M.extract(g, range(4)).det() for g in combinations(range(6), 4)])
        basis.append([prod(point[i] for i in idx) for idx in monomials])
    B, Y = _matrix(k, basis), _matrix(k, values)
    assert B.rank() == 35 and Y.rank() == 10+m
    # The six relations use different bases. Compare the spans, not ordered lists.
    assert Y.hstack(B*minors).rank() == 10+m


def _table(m, sign, w):
    k, q = field(m), root(m, sign)
    x, y, t, z = _eye(4, k).to_list()
    words = _mon(4, 3)

    def cubic(d):
        return _matrix(k, [[d.get(''.join('xytz'[i] for i in row), 0)] for row in words])

    if m == 3:
        params = (k.one, k.zero, k.zero)
        b = 1+2*q
        g = _cols([cubic({'xyz': 1}),
                   cubic({'ytt': 1, 'xtt': 1, 'xxt': -b, 'xxy': 1,
                          'xxx': -1, 'xyy': -1}),
                   cubic({'ytz': 1}), cubic({'ttz': 1, 'xtz': -b, 'xxz': -1})])
        L = [_matrix(k, [[0, 0, -1, 0], [0]*4, x, [0]*4]),
             _matrix(k, [[1, -1, 0, 0], [0, 0, 0, -1], t, x]),
             _matrix(k, [[1, 0, b, 0], [0]*4, [0, 0, -1, 0], y])]
        f = _cols(_cubic_basis(sign))
        assert _same(f.extract((5, 6, 7), (0, 1, 2)),
                     _matrix(k, [[1, 0, 0], [0, -1, 1], [-q, 0, q]]))
        forms = [_stack([p[i:i+1, :] for p in L]) for i in range(4)]
        minors = _minors(forms, 2)
        assert minors.shape == (10, 18) and minors.rank() == 9
        assert minors[4:5, :].is_zero_matrix  # second variable squared
    else:
        params = (k.one, k.one, w)
        g = _cols([cubic({'ytz': 1}),
                   cubic({'xtt': 1, 'xxy': 1, 'yyy': -1, 'yzz': w}),
                   cubic({'ttz': 1}), cubic({'xxz': 1, 'yyz': -1, 'zzz': w})])
        L = [_matrix(k, [[0, 0, -1, 0], [0]*4, y, [0]*4]),
             _matrix(k, [[0]*4, [0, 0, 0, -1], x, y])]
        minors = _minors(L, 3)
        assert minors.shape == (4, 16) and minors.rank() == 3
        assert minors[:1, :].is_zero_matrix  # first variable cubed

    R = chart(m, sign, params)[0]
    _evaluations(R, m, q, w)
    G, H = _syzygies(R, m)
    assert g.rank() == G.hstack(g).rank() == 4 and len(H) == 6-m
    assert _matrix(k, [p.to_list_flat() for p in L]).rank() == len(H)
    for p in L:
        products = [_mult(p[i:i+1, :].transpose(), 3)*g[:, i:i+1]
                    for i in range(4) if not p[i:i+1, :].is_zero_matrix]
        assert sum(products[1:], products[0]).is_zero_matrix
    assert _center(R, m).hstack(_matrix(k, [z]).transpose()).rank() == 1
    print('syzygies', m, sign, 'split' if not w else 'open', 10+m, 4, len(H))


def frames(k):
    q = k.unit
    a = _matrix(k, [[1, 2, 1, 0], [q, 1, 0, 0], [0, 0, 1, 1], [1, 0, 0, 1]])
    b = _matrix(k, [[3, 1, 0, 1], [1, 1, 0, 0], [1, 0, 1, 0], [1, 0, q, 1]])
    c = _matrix(k, [[(2 if i == j else q if j > i else 0) for j in range(6)]
                    for i in range(6)])
    assert a.det() and b.det() and c.det()
    return a, b, c


def _inversion(m, sign, w):
    k, q = field(m), root(m, sign)
    data = (q+1, q-2, q+3) if m == 3 else (q-1, q+2, w)
    a, b, c = frames(k)
    R = chart(m, sign, data, (a, b))[0]*c
    x = recover(R)
    assert x.order == m and x.sign == sign and first_shift(x) is None
    assert nakayama(x) is None
    f, g = x.frames
    assert f[:, 3:].hstack(a[:, 3:]).rank() == g[:, 3:].hstack(b[:, 3:]).rank() == 1
    assert chart(m, sign, x.parameters, x.frames)[0].hstack(R).rank() == 6
    d = generator(m, sign)
    original, top, _ = chart(m, sign, data)
    for j, s in product(range(m), (k.one, -k.one) if w else (q+3,)):
        h = _join(d**j, s)
        shifted = _tensor(a, a*h.inv())*original
        y = recover(shifted*c)
        assert first_shift(y) == (j, s)
        if j == 0:
            u, v = isomorphism(x, y)
            assert (_tensor(u, v)*R).hstack(shifted).rank() == 6

        # The repeated ordinary relation must be the image of all three cuts.
        W = top
        for i in range(4):
            W = slot(W, a*(h.inv()**i), i)
        vals = W.to_list_flat()
        for step in (1, 4, 16):
            block = _matrix(k, [[vals[i*16*step+p*step+l]
                                for i in range(16//step) for l in range(step)]
                               for p in range(16)])
            assert block.hstack(shifted).rank() == 6
        cycle = W.extract([4*(i % 64)+i//64 for i in range(256)], [0])
        assert _same(slot(cycle, nakayama(y), 0), -W)
    print('two frames, ordinary shifts and Nakayama', m, sign, 'split' if not w else 'open')


if __name__ == '__main__':
    for order, sgn in product((3, 4), (-1, 1)):
        K = field(order)
        for value in ([K.zero] if order == 3 else [K.zero, K.one]):
            _table(order, sgn, value)
            _inversion(order, sgn, value)
