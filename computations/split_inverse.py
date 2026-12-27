"""Recognize H_6, X_6 and Eq_5 from an arbitrary rational first edge.

The output keys mixed, extra and isolated denote harmonic six-line (H_6),
cross-ratio six-line (X_6) and equianharmonic five-line (Eq_5) respectively.
The intersection with Bi_7 is reported as septic. The jordan key denotes
the nonclosed class of X_6 above b=-1.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM

from split_representatives import K, SWAP, describe, key, representative


class Outside(ValueError):
    """The edge is outside the union of the three split AS components."""


def require(ok, message):
    if not ok:
        raise Outside(message)


def _lie(edge):
    if edge.shape != (16, 6) or edge.rank() != 6:
        raise ValueError('Expected a 16 by 6 matrix of rank six')
    if not all(x.is_Rational for x in edge):
        raise ValueError('Expected rational entries')
    dual = sp.Matrix.hstack(*edge.T.nullspace()).T
    cols = []
    for i, j in product(range(4), repeat=2):
        for step, pitch in [(4, 1), (1, 4)]:
            x = [step*i+pitch*z for z in range(4)]
            y = [step*j+pitch*z for z in range(4)]
            cols.append((dual[:, x]*edge[y, :]).reshape(60, 1))
    directions = sp.Matrix.hstack(*cols)
    traces = sp.zeros(2, 32)
    for i in range(4):
        for j in range(2):
            traces[j, 10*i+j] = 1
    kernel = directions.col_join(traces).nullspace()
    return [(sp.Matrix(4, 4, v[::2]), sp.Matrix(4, 4, v[1::2])) for v in kernel]


def _quadratic(d):
    require(d != 0, 'Expected distinct eigenvalues')
    root = sp.sqrt(d)
    if root.is_Rational:
        return sp.QQ, sp.QQ.convert(root)
    domain = sp.QQ.algebraic_field(root)
    return domain, domain.unit


def _dm(matrix, domain):
    return DM.from_Matrix(matrix).convert_to(domain).to_dense()


def _eye(n, domain):
    return DM.eye(n, domain).to_dense()


def _build(domain, n, m, entry):
    return DM([[entry(i, j) for j in range(m)] for i in range(n)], (n, m), domain)


def _tensor(a, b):
    n, m = a.shape
    r, s = b.shape
    x, y = a.to_list(), b.to_list()
    return _build(a.domain, n*r, m*s, lambda i, j: x[i//r][j//s]*y[i % r][j % s])


def _trace(a):
    return sum((a[i, i].element for i in range(a.shape[0])), a.domain.zero)


def _same(a, b):
    return (a-b).is_zero_matrix


def _number(domain, x):
    ans = domain.to_sympy(x)
    if not ans.is_Rational:
        raise AssertionError('The geometric class coordinate must descend')
    return ans


def _columns(a, eigenvalues):
    b = _eye(4, a.domain)
    parts = []
    for root, mult in eigenvalues:
        ns = (a-b.scalarmul(root)).nullspace().transpose().to_dense()
        require(ns.shape[1] == mult, 'Incompatible joint weight spaces')
        parts.append(ns)
    return parts[0].hstack(*parts[1:])


def _adapt(edge, a, b, domain, eigenvalues):
    l = _columns(_dm(a, domain), eigenvalues)
    r = _columns(_dm(b, domain), eigenvalues)
    return _tensor(l.inv(), r.inv())*_dm(edge, domain)


def _mixed_frames(lie):
    (a, b), (c, d) = lie
    # Each of the three possible joint-weight collisions excludes at most one n.
    for n in range(4):
        x, y = a+n*c, b+n*d
        f = x.charpoly()
        if f.all_coeffs() != y.charpoly().all_coeffs():
            continue
        h = sp.gcd(f, f.diff())
        if h.degree() != 1:
            continue
        rho = -h.nth(0)/h.nth(1)
        p = f.exquo(h*h)
        delta = p.nth(1)**2/4-p.nth(0)
        if not delta or not p.eval(rho):
            continue
        domain, root = _quadratic(delta)
        mu = domain.convert(-p.nth(1)/2)
        eigen = [(mu+root, 1), (mu-root, 1), (domain.convert(rho), 2)]
        return _columns(_dm(x, domain), eigen), _columns(_dm(y, domain), eigen)
    raise Outside('No mixed flip weight pattern')


def _mixed_spaces(edge, lie):
    l, r = _mixed_frames(lie)
    return _tensor(l.inv(), r.inv())*_dm(edge, l.domain)


def _rows(m, rows):
    return m.extract(rows, range(m.shape[1]))


def _normalize(edge, pivots):
    selected = _rows(edge, pivots)
    require(selected.det(), 'One projection in the split decomposition is singular')
    return edge*selected.inv()


def _pure(edge, rows, col):
    block = _rows(edge, rows)
    require(block.rank() == 1, 'Expected a pure relation line')
    v = block[:, col:col+1].to_list()
    matrix = _build(edge.domain, 2, 2, lambda i, j: v[2*i+j][0])
    require(matrix.det(), 'Degenerate pure relation')
    return matrix


def _pivot(edge, rows):
    for i in rows:
        if not edge[i:i+1, :].is_zero_matrix:
            return i
    raise Outside('Missing pure relation')


def _mixed_data(a):
    domain = a.domain
    yy = [10, 11, 14, 15]
    m = _normalize(a, [1, 2, 3, 6, 7, _pivot(a, yy)])
    require(_rows(m, [0, 5]).is_zero_matrix, 'Unexpected pure singleton relation')
    for rows, first, last in [([4], 0, 1), ([8, 12], 1, 3), ([9, 13], 3, 5)]:
        block = _rows(m, rows)
        require(block[:, :first].is_zero_matrix and block[:, last:].is_zero_matrix,
                'Incompatible singleton supports')
    # xz - p zx, x y - f(y) x and z y - g(y) z.
    p = -m[4, 0].element
    f, g = -_rows(m, [8, 12])[:, 1:3], -_rows(m, [9, 13])[:, 3:5]
    require(p and f.det() and g.det(), 'Singular mixed rewriting')
    n0 = _pure(m, yy, 5)
    n = n0*g.transpose()
    a = (f*g.inv()).scalarmul(domain.one/p)
    require(not _trace(a) and _same(n, n.transpose()) and _same(a*n, n*a.transpose()),
            'The two lines are incompatible with the pure plane')
    return p, f, g, n0, a


def _mixed(m):
    domain = m.domain
    q = -_mixed_data(m)[-1].det()
    return key('mixed', _number(domain, -q-domain.one/q))


def _split_blocks(edge, pair):
    a, b = pair
    delta = sp.trace(a*a)/4
    require(a*a == delta*sp.eye(4) and b*b == delta*sp.eye(4),
            'Expected two equal quadratic weight polynomials')
    domain, root = _quadratic(delta)
    z = _adapt(edge, a, b, domain, [(root, 2), (-root, 2)])
    xx, yy = [0, 1, 4, 5], [10, 11, 14, 15]
    m = _normalize(z, [_pivot(z, xx), _pivot(z, yy), 2, 3, 6, 7])
    r, d = _pure(m, xx, 0), _pure(m, yy, 1)
    # Output pairs Y X are read with the X index first.
    out = _rows(m, [8, 12, 9, 13])
    require(out[:, :2].is_zero_matrix and out[:, 2:].det(), 'Not an invertible mixed graph')
    eye = _eye(2, domain)
    f = _tensor(r.inv().transpose(), eye)*out[:, 2:]*_tensor(eye, d.transpose())
    return _dm(K, domain)*f, r, d, out[:, 2:]


def _split_operator(edge, pair):
    return _split_blocks(edge, pair)[0]


def _partial(a, side):
    domain = a.domain
    data = a.to_list()

    def index(i, k):
        return 2*i+k if side == 0 else 2*k+i

    def entry(i, j):
        return (data[index(i, 0)][index(j, 0)]+data[index(i, 1)][index(j, 1)])/domain(2)

    return _build(domain, 2, 2, entry)


def _extra(l):
    domain = l.domain
    i2, i4 = _eye(2, domain), _eye(4, domain)
    a, b = _partial(l, 0), _partial(l, 1)
    alpha, beta = -a.det(), -b.det()
    require(alpha and alpha != beta and alpha+beta and not b.is_zero_matrix,
            'Degenerate partial traces')
    x, y = _tensor(a, i2), _tensor(i2, b)
    h = (x*y-i4.scalarmul(alpha)).inv()*(l-x-y)
    v = h.to_list()
    flat = _build(domain, 4, 4, lambda i, j: v[2*(i//2)+j//2][2*(i % 2)+j % 2])
    require(flat.rank() == 1 and _same(h*h, i4.scalarmul(domain.one/alpha)),
            'The correction has wrong tensor rank or square')
    require((h*x+x*h).is_zero_matrix and (h*y+y*h).is_zero_matrix,
            'Missing anticommutation')
    if not beta:
        return key('jordan')
    return key('extra', _number(domain, -((beta-alpha)/(beta+alpha))**2))


def _isolated(l):
    domain = l.domain
    i = _eye(2, domain)
    g = l.scalarmul(domain(4)/_trace(l))
    v = g.inv().scalarmul(domain(16))
    require(_trace(v) == domain(4), 'Incompatible inverse trace')
    a, c = _partial(g, 0)-i, _partial(v, 0)-i
    b, d = _partial(v, 1)-i, _partial(g, 1)-i
    h = (domain(3)+a.det())/domain(2)
    require(h*h == domain(-3), 'Missing quadratic orientation of the isolated orbit')

    def basis(a, c, h):
        require(-c.det() == domain(3)+domain(2)*h and -a.det() == domain(3)-domain(2)*h
                and _trace(a*c) == domain(6), 'Incompatible pair of binary matrices')
        return (i, a, c, a*c-i.scalarmul(domain(3)))

    p, q = basis(a, c, h), basis(b, d, -h)
    one, two, three, four, nine, twelve = map(domain, (1, 2, 3, 4, 9, 12))
    z = domain.zero
    table = [[one, three, three-two*h, z], [three-two*h, four*h+three, two*h+three, z],
             [three, two*h-nine, four*h+three, -twelve], [z, twelve, z, -twelve*h]]
    for r, s in product(range(4), repeat=2):
        require(_trace(g*_tensor(p[r], q[s])) == four*table[r][s], 'Isolated trace mismatch')
    return key('isolated')


def _square(domain):
    if domain == sp.QQ:
        return sp.S.One
    return _number(domain, domain.unit**2)


def analyze(edge):
    """Geometric key and a representative of the square class ordering the weights."""
    lie = _lie(edge)
    if len(lie) == 2:
        m = _mixed_spaces(edge, lie)
        return _mixed(m), _square(m.domain)
    require(len(lie) == 1, 'Projective stabilizer dimension outside 1,2')
    l = _split_operator(edge, lie[0])
    for trial in (0, 1):
        if trial:
            # Interchange of summands, up to conjugation by J tensor J.
            s = _dm(SWAP, l.domain)
            l = s*l.inv()*s
        try:
            result = _isolated(l) if _trace(l) else _extra(l)
            return result, _square(l.domain)
        except Outside:
            if trial:
                raise


def recover(edge):
    return analyze(edge)[0]


def _label(k):
    name, v = k
    return [name, None if v is None else str(v)]


def _shift(k):
    name, v = k
    return ('extra', 1/v) if name == 'extra' else k


def limits(k):
    """Return the class itself and all proper indexed AS degenerations."""
    return (k, ('mixed', sp.Integer(2))) if k[0] == 'jordan' else (k,)


def summary(k):
    name, v = k
    if name == 'jordan':
        components = ['extra']
    else:
        components = [name]
        if name == 'mixed' and v in (-2, 2):
            components.append('extra' if v == 2 else 'septic')
    return dict(in_three_components=True, geometric_key=_label(k),
                geometric_period=describe(name, v)['geometric_period'],
                one_shift=_label(_shift(k)), components=components,
                proper_limits=[_label(t) for t in limits(k)[1:]])


def compare(source, target):
    return dict(geometric_isomorphism=source == target,
                one_shift_isomorphism=_shift(source) == target,
                specializes_to=target in limits(source))


def load_edge(path):
    values = json.loads(Path(path).read_text())
    if (not isinstance(values, list) or len(values) != 96
            or not all(type(x) in (str, int) for x in values)):
        raise ValueError('Expected 96 row-major entries, integers or fractional strings')
    return sp.Matrix(16, 6, [sp.Rational(x) for x in values])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('target', nargs='?')
    parser.add_argument('--export', choices=('edge', 'window'))
    args = parser.parse_args()
    if args.export and args.target:
        parser.error('Export takes a single edge')
    try:
        results, orders = [], []
        for path in [args.source]+([args.target] if args.target else []):
            try:
                geometric, square = analyze(load_edge(path))
                results.append(geometric)
                orders.append(square)
            except Outside as exc:
                if args.export:
                    parser.error(str(exc))
                print(json.dumps(dict(in_three_components=False, input=path, reason=str(exc))))
                return
        if args.export:
            window = args.export == 'window'
            m = representative(*results[0], window=window)
            result = list(map(int if window else str, m))
        elif args.target:
            result = compare(*results)
            result['same_ordering_field'] = bool(sp.sqrt(orders[0]/orders[1]).is_Rational)
        else:
            result = summary(results[0])
            result.update(ordering_square=str(orders[0]), weights_split=orders[0] == 1)
        print(json.dumps(result))
    except (ValueError, TypeError, OSError, ZeroDivisionError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
