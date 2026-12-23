"""Rational parametrizations of both pairs of signed elliptic components.

All scalar arithmetic in the executable part is in QQ(q).  Write each
coefficient as a pair in the basis (1,q).  The two signs use the same
quadratic field with the two possible choices of its primitive root.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM

from split_inverse import _build, _eye, _tensor


@lru_cache(None)
def field(m):
    if m not in (3, 4):
        raise ValueError('Expected order three or four')
    return sp.QQ.algebraic_field((sp.sqrt(-3)-1)/2 if m == 3 else sp.I)


def root(m, sign):
    if sign not in (-1, 1):
        raise ValueError('Expected a sign')
    return field(m).unit**sign


def coeff(k, value):
    """Read a rational or a pair of rationals, without evaluating expressions."""
    if isinstance(value, (str, int, sp.Rational)):
        value = value.split(',') if isinstance(value, str) and ',' in value else (value, 0)
    a, b = value
    return k.convert(sp.Rational(a))+k.unit*k.convert(sp.Rational(b))


def pair(x):
    b, a = ([0, 0]+x.to_list())[-2:]
    return [str(a), str(b)]


def entries(mat):
    return [[pair(x) for x in row] for row in mat.to_list()]


def _matrix(k, rows):
    return DM([[k.convert(x) for x in row] for row in rows],
              (len(rows), len(rows[0])), k)


@lru_cache(None)
def generator(m, sign=1):
    k, q = field(m), root(m, sign)
    if m == 3:
        return _matrix(k, [[-1, -q, -q-1], [1, 0, q], [-q, 1, 1]])
    return _matrix(k, [[1, 0, 0], [0, -1, 0], [0, 0, -q]])


def _evaluate(d, values):
    x, y, z = values
    return _eye(3, d.domain).scalarmul(x)+d.scalarmul(y)+(d*d).scalarmul(z)


def slot(vector, a, pos):
    """Apply a to a single factor of a column tensor."""
    n, size = a.shape[0], vector.shape[0]
    pitch = size//n**(pos+1)
    if not pitch or pitch*n**(pos+1) != size:
        raise ValueError('Invalid tensor position')
    x, y = vector.to_list_flat(), a.to_list()

    def value(i, _):
        t = (i//pitch) % n
        return sum((r*x[i+(j-t)*pitch] for j, r in enumerate(y[t]) if r), a.domain.zero)
    return _build(a.domain, size, 1, value)


@lru_cache(None)
def _cubic_basis(sign):
    k, q = field(3), root(3, sign)
    d = generator(3, sign)
    f = _matrix(k, [[q, -q-1, -q-2, 0, 0, 1, 0, -q, -q,
                     1, q, q+1, 0, 0, 0, q, 0, -1,
                     -q-2, 1, -2*q, q+1, 0, q, -q, q+1, q+2]]).transpose()
    out = [f, f-f, f-f]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        v, p = f, f
        for _ in range(2):
            v = slot(slot(v, d, i), d.inv(), j)
            p = p+v
        p = p.scalarmul(k.one/3)
        for e in (1, 2):
            p = slot(p, d, i)
            out[e] = out[e]+p
    return tuple(out)


def _ternary(m, sign, params):
    k, q = field(m), root(m, sign)
    if m == 3:
        norm = _evaluate(generator(3, sign), params).det()
        if not norm:
            raise ValueError('The cubic norm must be nonzero')
        f, g, h = _cubic_basis(sign)
        a, b, c = params
        return f.scalarmul(a)+g.scalarmul(b)+h.scalarmul(c), k.zero, (norm,)
    u, v, w = params
    if not u or not v:
        raise ValueError('Both u and v must be nonzero')
    t, r = u*u*v, u*v
    f = {0: -k.one, 4: t, 10: -t, 12: t, 17: q*r, 23: r, 25: -q*r}
    return _build(k, 27, 1, lambda i, j: f.get(i, k.zero)), w, (v, w)


def _edge(f, w):
    k, x = f.domain, f.to_list_flat()

    def block(i, j):
        a, b = divmod(i, 4)
        if j < 3:
            if max(a, b) < 3:
                return x[9*a+3*b+j]
            return -w if a == b == 3 and j == 0 else k.zero
        return k.convert(int((a, b) == (3, j-3))-int((a, b) == (j-3, 3)))
    return _build(k, 16, 6, block)


def _top(f, w):
    k, x = f.domain, f.to_list_flat()
    words = {}
    for i, t in enumerate(product(range(3), repeat=3)):
        for z in range(4):
            words[t[:z]+(3,)+t[z:]] = x[i] if z % 2 == 0 else -x[i]
    for z in range(4):
        words[(3,)*z+(0,)+(3,)*(3-z)] = w if z % 2 == 0 else -w
    return _matrix(k, [[words.get(t, k.zero)] for t in product(range(4), repeat=4)])


def chart(m, sign, params, frames=()):
    """Return relation matrix, top column and raw power-class invariants.

    Supply zero, two or four invertible matrices over the indicated domain.
    Two frames only change the edge. A four-frame input also changes the top.
    """
    k = field(m)
    if len(params) != 3 or len(frames) not in (0, 2, 4):
        raise ValueError('Expected three coefficients and zero, two or four frames')
    for g in frames:
        if g.shape != (4, 4) or g.domain != k or not g.det():
            raise ValueError('Expected invertible four by four matrices over QQ(q)')
    f, w, key = _ternary(m, sign, params)
    r = _edge(f, w)
    W = _top(f, w)
    if frames:
        r = _tensor(*frames[:2])*r
    if len(frames) == 4:
        for i, g in enumerate(frames):
            W = slot(W, g, i)
    return r, W, key


def _power_root(k, value, n):
    if not value:
        return k.zero
    x = sp.Dummy('x')
    f = sp.Poly(x**n-k.to_sympy(value), x, domain=k)
    for p, _ in f.factor_list()[1]:
        if p.degree() == 1:
            return -p.rep.nth(0)/p.rep.nth(1)
    return None


def _join(h, s):
    k = h.domain
    return h.hstack(DM.zeros((3, 1), k).to_dense()).vstack(_matrix(k, [[0, 0, 0, s]]))


def compare(m, sign, source, target):
    """A simultaneous ordinary frame between two standard representatives.

    None means that the two indexed forms differ over the quadratic field.
    For arbitrary chart frames conjugate on the left and on the right.
    """
    k, q = field(m), root(m, sign)
    _, _, src = _ternary(m, sign, source)
    _, _, dst = _ternary(m, sign, target)
    if m == 4:
        y = _power_root(k, dst[0]/src[0], 4)
        if y is None or bool(src[1]) != bool(dst[1]):
            return None
        s = _power_root(k, dst[1]/src[1], 2) if src[1] else k.one
        if s is None:
            return None
        p = target[0]/source[0]*y**2
        return _matrix(k, [[1, 0, 0, 0], [0, p, 0, 0], [0, 0, y, 0], [0, 0, 0, s]])
    c = _power_root(k, dst[0]/src[0], 3)
    if c is None:
        return None
    d = generator(3, sign)
    e = (_evaluate(d, target)*_evaluate(d, source).inv()).scalarmul(k.one/c)
    # h=e sigma(h) in the etale cubic algebra. Evaluation on a cyclic
    # covector identifies this system with three equations in the basis 1,d,d^2.
    rows = [(r-(e*r).scalarmul(q**i))[:1, :] for i, r in
            enumerate((_eye(3, k), d, d*d))]
    ker = rows[0].vstack(*rows[1:]).transpose().nullspace()
    if ker.shape != (1, 3):
        raise ArithmeticError('Unexpected dimension in the norm-one equation')
    return _join(_evaluate(d, ker.to_list_flat()), k.one)


def normalized_frame(m, tail):
    """The twelve free entries are the three rows after the first."""
    k = field(m)
    if len(tail) != 12:
        raise ValueError('Expected twelve entries after the normalized row')
    row = [1, 0, 0, 1] if m == 3 else [1]*4
    g = _matrix(k, [row]+[tail[i:i+4] for i in range(0, 12, 4)])
    if not g.det():
        raise ValueError('Singular normalized frame')
    return g


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('order', type=int, choices=(3, 4))
    p.add_argument('parameters', nargs=3, help='A B C for order three, U V W for order four')
    p.add_argument('--sign', type=int, choices=(-1, 1), default=1)
    p.add_argument('--compare', nargs=3)
    p.add_argument('--export', choices=('edge', 'top'))
    args = p.parse_args()
    m, s = args.order, args.sign
    k = field(m)
    try:
        data = [coeff(k, x) for x in args.parameters]
        r, W, key = chart(m, s, data)
        out = dict(order=m, sign=s, split=m == 3 or not key[1],
                   powers=[3] if m == 3 else [4, 2] if key[1] else [4],
                   values=[pair(x) for x in key if x])
        if args.compare:
            other = [coeff(k, x) for x in args.compare]
            g = compare(m, s, data, other)
            out['equivalent'] = g is not None
            if g is not None:
                out['frame'] = entries(g)
        if args.export:
            out[args.export] = entries(r if args.export == 'edge' else W)
        print(json.dumps(out))
    except (ValueError, TypeError, ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
