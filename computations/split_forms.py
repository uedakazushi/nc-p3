"""Forms of three exceptional ordinary split algebras over QQ.

Read a relation space in an arbitrary ordinary basis, construct all rational
Jordan forms, or make explicit order-four descents at the extra simple point.
"""
from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
import json

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from component_charts import row_rank
from indexed_comparison import primitive
from split_graded import (I4, N, datum, describe, relations, top_line)
from split_inverse import (_dm, _eye, _lie, _number, _partial, _quadratic, _same,
                           _split_blocks, _tensor, _trace, load_edge, recover, require)


def jordan_form(sign, v, a, b):
    """The rational graded class (sign,v) with indexed square class a²+b²."""
    r = relations(datum('jordan', sign, v))
    a, b = sp.Rational(a), sp.Rational(b)
    if not (a.is_Rational and b.is_Rational and (a or b)):
        raise ValueError('Give two rationals, not both zero')
    field, h = _quadratic(a*a+b*b)
    if field == sp.QQ:
        return r
    # z z-bar = -1.  Invert the two explicit fixed bases.
    z = (field.convert(a)+h)/field.convert(b)
    half = field(1)/field(2)
    f = _dm(I4, field)
    for i, j, x in [(0, 0, half), (0, 1, -half*z), (1, 0, half/h),
                    (1, 1, half*z/h), (3, 3, field.one/h)]:
        f[i, j] = x
    normal = (_tensor(f, f)*_dm(r, field)).transpose().rref()[0]
    return Matrix([[_number(field, x) for x in row] for row in normal.to_list()]).T


def jordan_square(edge):
    """Square class on any indexed rational Jordan edge, in either frame order."""
    require(recover(edge) == ('jordan', None), 'Expected a Jordan first edge')
    op = _split_blocks(edge, _lie(edge)[0])[0]
    values = [-_partial(op, i).det() for i in range(2)]
    assert op.domain == sp.QQ and values.count(sp.QQ.zero) == 1
    return _number(sp.QQ, sum(values))


@lru_cache(None)
def _coefficients(exponent):
    """Sum the sixteen conjugates of each normalized term in the 17th roots."""
    terms = []
    for i in range(16):
        k = (-exponent*i) % 8
        terms.append((pow(3, i, 17), k % 4, 1 if k < 4 else -1))
    result = Counter()
    for x, y, z in product(terms, repeat=3):
        idx = (1+x[0]+y[0]+z[0]) % 17
        result[x[1], y[1], z[1]] += x[2]*y[2]*z[2]*(16 if idx == 0 else -1)
    return result


def cyclotomic_window(j, exponent):
    """Apply the descent with character 3 mod 17 -> exponent mod 4."""
    r = relations(datum('eighth', j, 1, 0))
    exponent = sp.Rational(exponent)
    if not exponent.is_Integer:
        raise ValueError('The exponent must be integral')
    e = int(exponent) % 4
    w = Matrix(16, 16, top_line(r))
    if not e:
        return w
    result = sp.zeros(16)
    powers = [N**i for i in range(4)]
    for (a, b, c), value in _coefficients(e).items():
        if value:
            result += value*kron(I4, powers[a])*w*kron(powers[b], powers[c]).T
    return Matrix(16, 16, primitive(result))


def _ordinary_top(r):
    """The input is already the first edge of a positive-dimensional AS window."""
    left, right = kron(r, I4), kron(I4, r)
    require(row_rank(left.row_join(right).tolist()) == 44, 'Wrong degree-three overlap')
    w = top_line(r)
    p, q = Matrix(4, 64, w), Matrix(64, 4, w).T
    cols = list(q.rref()[1])
    require(len(cols) == 4, 'Degenerate final letter')
    n = -p[:, cols]*q[:, cols].inv()
    require(n.det() and p == -n*q, 'Not cyclic with invertible linear Nakayama')
    z = Matrix(16, 16, w)
    require(row_rank(z.tolist()) == 6, 'The ordinary top line has deficient middle rank')
    return n


def _torus_key(r, kind):
    a, b = _lie(r)[0]
    require(a == b, 'The two connected actions must coincide')
    op, x, y, f = _split_blocks(r, (a, b))
    field = op.domain
    if kind == 'jordan':
        alpha = -_partial(op, 0).det()
        if not alpha:
            op, x, y, f = _split_blocks(r, (-a, -b))
            alpha = -_partial(op, 0).det()
        assert field == sp.QQ and alpha
        sign = 1 if _same(y, y.transpose()) else -1
        assert _same(y, y.transpose().scalarmul(field(sign)))
        v = _number(field, _trace(f)/field(2))
        return datum(kind, sign, v), _number(field, alpha)
    g = op.scalarmul(field(4)/_trace(op))
    h = (field(3)+(_partial(g, 0)-_eye(2, field)).det())/field(2)
    assert h*h == field(-3)
    ratio = field(2)*_trace(f)/(h-field.one)
    if ratio == -field.one:
        return datum(kind, 0, 1), None
    slope = (field.one-ratio)/(h*(field.one+ratio))
    return datum(kind, 1, _number(field, slope)), None


def identify(r):
    """Return the geometric ordinary label, Jordan square representative and Nakayama."""
    k = recover(r)
    require(k in [('isolated', None), ('jordan', None), ('extra', 1)],
            'Outside the three exceptional indexed classes')
    n = _ordinary_top(r)
    if k[0] == 'extra':
        fixed = 6-row_rank(((kron(n, n)-sp.eye(16))*r).tolist())
        assert fixed in (0, 2) and n**4 == -I4
        return ('eighth', fixed), None, n
    p, delta = _torus_key(r, k[0])
    return p, delta, n


def information(r):
    p, delta, _ = identify(r)
    if p[0] == 'eighth':
        return dict(kind=p[0], fixed_relations=p[1], linear_nakayama_order=8)
    result = describe(p)
    if delta is not None:
        result['indexed_square_class'] = str(delta)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--edge', metavar='SOURCE.json')
    source.add_argument('--jordan', nargs=4, metavar=('SIGN', 'V', 'A', 'B'))
    source.add_argument('--cyclotomic', nargs=2, metavar=('J', 'EXPONENT'))
    parser.add_argument('--export', choices=('edge', 'window'))
    args = parser.parse_args()
    try:
        if args.edge:
            r = load_edge(args.edge)
            if args.export:
                identify(r)
        elif args.jordan:
            r = jordan_form(*args.jordan)
        else:
            w = cyclotomic_window(*args.cyclotomic)
            r = w.T.rref()[0][:6, :].T
        if args.export == 'edge':
            result = list(map(str, r))
        elif args.export == 'window':
            result = top_line(r)
        else:
            result = information(r)
        print(json.dumps(result))
    except (ValueError, TypeError, ZeroDivisionError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
