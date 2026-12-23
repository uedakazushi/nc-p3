"""Recover signed elliptic AS windows from an arbitrary first edge over QQ(q).

The order is specified by the coefficient field, not by an orientation.
Only linear systems are needed up to the final optional comparison of forms.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from sympy.polys.matrices import DomainMatrix as DM

from elliptic_charts import (chart, coeff, compare, entries, field, generator, pair, root,
                              slot, _cubic_basis, _join, _matrix)
from split_inverse import _build, _eye, _same, _tensor


class Outside(ValueError):
    """The given subspace is not in either signed elliptic AS component."""


def _need(ok, message):
    if not ok:
        raise Outside(message)


def _ns(a):
    return a.nullspace(divide_last=True).transpose().to_dense()


def _stack(items):
    a, *b = items
    return a.vstack(*b)


def _cols(items):
    a, *b = items
    return a.hstack(*b)


def _one(a):
    v = _ns(a)
    _need(v.shape[1] == 1, 'Expected a one-dimensional kernel')
    return v


def _col(a):
    cols = a.rref()[1]
    return a.extract(range(a.shape[0]), cols)


def _unvec(v, h, w):
    x = v.to_list_flat()
    return DM([x[i*w:(i+1)*w] for i in range(h)], (h, w), v.domain)


def _vec(a):
    return _unvec(a, a.shape[0]*a.shape[1], 1)


def _sum(items):
    a, *b = items
    return sum(b, a)


def _solve(a, b):
    pivots = a.transpose().rref()[1]
    _need(len(pivots) == a.shape[1], 'Deficient coefficient matrix')
    y = a.extract(pivots, range(a.shape[1])).inv()*b.extract(pivots, range(b.shape[1]))
    _need(_same(a*y, b), 'Incompatible linear equations')
    return y


@lru_cache(None)
def _mon(n, deg):
    return tuple(combinations_with_replacement(range(n), deg))


def _minors(forms, degree):
    """Columns of the minor span of a matrix of linear forms."""
    k = forms[0].domain
    x = [a.to_list() for a in forms]
    h, w = forms[0].shape
    n = len(x)

    @lru_cache(None)
    def det(rows, cols):
        if not rows:
            return {(): k.one}
        out = {}
        for j, c in enumerate(cols):
            sub = det(rows[1:], cols[:j]+cols[j+1:])
            for i, a in enumerate(x):
                u = a[rows[0]][c]
                if not u:
                    continue
                if j % 2:
                    u = -u
                for t, z in sub.items():
                    p = tuple(sorted(t+(i,)))
                    out[p] = out.get(p, k.zero)+u*z
        return {p: z for p, z in out.items() if z}
    mons = _mon(n, degree)
    cols = [[det(r, c).get(t, k.zero) for t in mons]
            for r in combinations(range(h), degree) for c in combinations(range(w), degree)]
    det.cache_clear()
    return _matrix(k, cols).transpose()


@lru_cache(None)
def _times(k, degree):
    """Multiplication by each variable in the symmetric algebra."""
    old = _mon(4, degree)
    new = {t: i for i, t in enumerate(_mon(4, degree+1))}
    out = []
    for i in range(4):
        rows = [[k.zero]*len(old) for _ in new]
        for j, t in enumerate(old):
            rows[new[tuple(sorted(t+(i,)))]][j] = k.one
        out.append(DM(rows, (len(new), len(old)), k))
    return tuple(out)


def _mult(v, degree):
    return _sum([a.scalarmul(c) for a, c in zip(_times(v.domain, degree),
                                                 v.to_list_flat(), strict=True) if c])


def _pure(a, n, degree):
    """Extract a projective vector from its symmetric power."""
    x = dict(zip(_mon(n, degree), a.to_list_flat(), strict=True))
    ys = _mon(n, degree-1)
    p = _build(a.domain, n, len(ys), lambda i, j: x[tuple(sorted((i,)+ys[j]))])
    y = _col(p)
    _need(y.shape[1] == 1, 'Not a pure symmetric power')
    return y


def _syzygies(r, m):
    k = r.domain
    j = _minors([r[4*i:4*i+4, :] for i in range(4)], 4)
    dual = _ns(j.transpose()).transpose()
    _need(dual.shape[0] == 25-m, 'Unexpected dimension of quartic minor span')
    mul = _times(k, 3)
    g = _ns(_stack([dual*p for p in mul]))
    _need(g.shape[1] == 4, 'Expected four cubics')
    cols = [p*g for p in mul]
    h = _ns(_cols([b[:, i:i+1] for i in range(4) for b in cols]))
    _need(h.shape[1] == 6-m, 'Wrong number of linear syzygies')
    return g, [_unvec(h[:, j:j+1], 4, 4) for j in range(h.shape[1])]


def _center(r, m):
    k = r.domain
    g, syz = _syzygies(r, m)
    if m == 3:
        forms = [_stack([a[i:i+1, :] for a in syz]) for i in range(4)]
        dual = _minors(forms, 2).transpose()
        t = _pure(_one(dual), 4, 2)
        z = _col(_sum([a.scalarmul(c) for a, c in zip(forms, t.to_list_flat())]).transpose())
        _need(z.shape[1] == 1, 'Missing central line')
        return z

    a = _pure(_one(_minors(syz, 3).transpose()), 2, 3)
    p = _sum([x.scalarmul(c) for x, c in zip(syz, a.to_list_flat())])
    L, C = _col(p.transpose()), g*_col(p)
    _need(L.shape[1] == 2, 'Expected a rank-two syzygy')
    dual = _ns(C.transpose()).transpose()
    q = _one(_stack([dual*_mult(L[:, i:i+1], 2) for i in range(2)]))
    terms = dict(zip(_mon(4, 2), q.to_list_flat(), strict=True))
    grad = _build(k, 4, 4, lambda i, j: terms[tuple(sorted((i, j)))]*(2 if i == j else 1))
    t = _one(_stack([_ns(a.transpose()).transpose() for a in (L, grad)]))
    return _solve(_mult(t, 1), q)


def _ordinary(r, z):
    """Recover two frames with the same ordinary basis and zero linear correction."""
    k, I, J = r.domain, _eye(4, r.domain), _eye(3, r.domain)
    # Choose a complement to the central letter in the first factor.
    pivot = next(i for i, v in enumerate(z.to_list_flat()) if v)
    left = I.extract(range(4), [i for i in range(4) if i != pivot]).hstack(z)
    a = _tensor(left.inv(), I)*r
    dual = _ns(a[:12, :].transpose()).transpose()
    right_z = _one(_stack([dual[:, 4*i:4*i+4] for i in range(3)]))
    # The whole subspace U tensor right_z has unique preimages in the six-plane.
    pre = _solve(a[:12, :], _tensor(J, right_z))
    right = (-a[12:, :]*pre).hstack(right_z)
    _need(right.det(), 'Noninvertible comparison between the two positions')
    b = _tensor(I, right.inv())*a
    rows = [4*i+j for i, j in product(range(3), repeat=2)]
    pure = b.extract(rows, range(6))
    cols = pure.rref()[1]
    _need(len(cols) == 3, 'Expected a ternary quotient of rank three')
    pure = pure.extract(range(9), cols)
    mixed = b.extract([3, 7, 11], cols)+b.extract([12, 13, 14], cols)
    # Solve (ell tensor I + I tensor ell) R = mixed, with ell a row.
    system = _cols([_vec((_tensor(J, f)+_tensor(f, J))*pure)
                    for f in [J[i:i+1, :] for i in range(3)]])
    ell = _solve(system, _vec(mixed)).transpose()
    change = I[:3, :].vstack(ell.hstack(_matrix(k, [[1]])))
    left, right = left*change, right*change
    return left, right, pure


def _rotation(R):
    k = R.domain
    eye = _eye(3, k)
    a, b = _tensor(R, eye), _tensor(eye, R)
    h = _one(a.hstack(-b))
    A, B = _unvec(h[:9, :], 3, 3), _unvec(h[9:, :], 3, 3)
    _need(A.det() and B.det(), 'The ternary cubic is degenerate')
    return a*h[:9, :], B*A.transpose().inv()


def _adapt_cubic(d, f):
    k = d.domain
    sign = next((s for s in (1, -1) if
                 _same(d**3, _eye(3, k).scalarmul(root(3, s)))), None)
    _need(sign, 'No primitive cubic orientation')
    D = generator(3, sign)
    for i in range(7):
        v = _matrix(k, [[1], [i], [i*i]])
        a = _cols([v, d*v, d*d*v])
        if a.det():
            break
    else:
        raise Outside('No cyclic vector for the rotation')
    e = _eye(3, k)[:, :1]
    frame = a*_cols([e, D*e, D*D*e]).inv()
    for i in range(3):
        f = slot(f, frame.inv(), i)
    coeffs = _solve(_cols(_cubic_basis(sign)), f).to_list_flat()
    scalar = next(x for x in coeffs if x)
    return sign, frame, tuple(x/scalar for x in coeffs)


def _adapt_quartic(d, r):
    k = d.domain
    eye = _eye(3, k)
    sign = next((s for s in (1, -1) if
                 (d+eye.scalarmul(root(4, s))).rank() == 2), None)
    _need(sign, 'Missing fourth-root eigenvalue')
    q = root(4, sign)
    frame = _cols([_one(d-eye.scalarmul(c)) for c in [k.one, -k.one, -q]])
    g = _join(frame.inv(), k.one)
    changed = _tensor(g, g)*r
    block = changed.extract([0, 6, 10, 3, 7, 11], range(6))
    _need(block.det(), 'Unexpected pivot rows in the normalized frame')
    changed = changed*block.inv()
    u = changed[1, 2].element/q
    _need(u and changed[5, 0].element, 'Degenerate diagonal parameters')
    return sign, frame, (u, -changed[5, 0].element/u**2, changed[15, 0].element)


@dataclass
class Model:
    order: int
    sign: int
    parameters: tuple
    frames: tuple
    powers: tuple

    def describe(self, matrices=False):
        val = {'order': self.order, 'sign': self.sign,
               'parameters': [pair(c) for c in self.parameters],
               'split': self.order == 3 or not self.powers[1],
               'values': [pair(c) for c in self.powers if c]}
        if matrices:
            val['frames'] = [entries(f) for f in self.frames]
        return val


def recover(r):
    """Membership by reconstruction, including the final equality of six-planes."""
    _need(r.shape == (16, 6) and r.rank() == 6, 'Expected a six-plane in 4 by 4')
    m = next((m for m in (3, 4) if r.domain == field(m)), None)
    _need(m, 'Use a specified cyclotomic quadratic field')
    z = _center(r, m)
    left, right, pure = _ordinary(r, z)
    f, d = _rotation(pure)
    if m == 3:
        sign, h, data = _adapt_cubic(d, f)
    else:
        rr = _tensor(left.inv(), right.inv())*r
        sign, h, data = _adapt_quartic(d, rr)
    frames = tuple(g*_join(h, r.domain.one) for g in (left, right))
    try:
        rebuilt, _, key = chart(m, sign, data, frames)
    except ValueError as exc:
        raise Outside(str(exc)) from exc
    _need(rebuilt.hstack(r).rank() == 6, 'The six-plane does not match its reconstruction')
    return Model(m, sign, data, frames, key)


def isomorphism(x, y):
    if (x.order, x.sign) != (y.order, y.sign):
        return None
    g = compare(x.order, x.sign, x.parameters, y.parameters)
    if g is None:
        return None
    return tuple(b*g*a.inv() for a, b in zip(x.frames, y.frames, strict=True))


def first_shift(x):
    """Right twist of the ordinary repetition or None if repetition fails."""
    a, b = x.frames
    g = b.inv()*a
    c = g[3, 3].element
    d = generator(x.order, x.sign)
    for j in range(x.order):
        h = d**j
        scale = ((h.inv()*g[:3, :3])[0, 0]).element
        if scale and _same(g, _join(h.scalarmul(scale), c)):
            s = c/scale
            if x.order == 3 or not x.powers[1] or s*s == d.domain.one:
                return j, s
    return None


def nakayama(x):
    shift = first_shift(x)
    if shift is None:
        return None
    j, s = shift
    d = generator(x.order, x.sign)
    v = _join((d**(1+4*j)).scalarmul(d.domain.one/s), s**3)
    a = x.frames[0]
    return a*v*a.inv()


def load(path):
    data = json.loads(Path(path).read_text())
    k = field(data['order'])
    rows = data['edge']
    if len(rows) != 16 or any(len(t) != 6 for t in rows):
        raise ValueError('Expected sixteen rows and six columns')
    return _matrix(k, [[coeff(k, x) for x in row] for row in rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('target', nargs='?')
    parser.add_argument('--matrices', action='store_true')
    args = parser.parse_args()
    output, models, shifts = [], [], []
    for path in [args.source]+([args.target] if args.target else []):
        try:
            x = recover(load(path))
        except Outside as err:
            output.append({'member': False, 'reason': str(err)})
            continue
        except (OSError, KeyError, TypeError, ValueError, ZeroDivisionError) as err:
            parser.error(str(err))
        info = x.describe(args.matrices)
        shift = first_shift(x)
        info.update(member=True, ordinary=shift is not None)
        if shift is not None:
            info['shift'] = [shift[0], pair(shift[1])]
            if args.matrices:
                info['nakayama'] = entries(nakayama(x))
        output.append(info)
        models.append(x)
        shifts.append(shift)
    out = {'inputs': output}
    if len(models) == 2:
        a, b = models
        out['geometric'] = (a.order, a.sign, output[0]['split']) == (
            b.order, b.sign, output[1]['split'])
        g = isomorphism(a, b)
        if a.order == b.order:
            out['indexed'] = g is not None
            if all(shifts):
                out['graded'] = g is not None and shifts[0] == shifts[1]
            if args.matrices and g is not None:
                out['comparison'] = [entries(h) for h in g]
                if out.get('graded'):
                    out['graded_frame'] = entries(g[0])
    print(json.dumps(out))


if __name__ == '__main__':
    main()
