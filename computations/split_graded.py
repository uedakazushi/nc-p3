"""Ordinary graded structures on three fixed rational indexed representatives.

Use --isolated A B or --eighth J A B with (A:B) projective, or --jordan E V.
Two optional sets of parameters for the same kind are compared over QQ and
over its algebraic closure.  The eighth-root label J counts fixed relations.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import json

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from indexed_comparison import _kernel, primitive
from split_representatives import I, J, Z, representative


I4 = sp.eye(4)
G_ISO = Matrix([[3, -3, 9, -3], [0, 0, -6, 0], [-3, 1, 3, -3], [2, 0, 0, 0]])
G_0 = Matrix([[-1, 1, 1, 0], [0, 0, -1, 0], [1, 0, 1, -1], [-1, 0, 0, 0]])
G_2 = Matrix([[-2, 2, 0, 0], [0, -1, 0, 1], [0, 0, 2, -2], [0, 1, 0, 1]])
N = Matrix([[-1, 1, 0, 0], [-1, 1, 1, 0], [0, 0, -1, 1], [-1, 0, -1, 1]])


def torus(d, a, b):
    return kron(Matrix([[a, d*b], [b, a]]), I)


def jordan(e, v):
    return sp.diag(Matrix([[1, e], [e, -1]]), v*Matrix([[0, e], [1, 0]]))


def datum(kind, *values):
    """Normalized parameters. All values are exact rationals."""
    arity = {'isolated': 2, 'jordan': 2, 'eighth': 3}
    if kind not in arity or len(values) != arity[kind]:
        raise ValueError('Use isolated A B, jordan E V or eighth J A B')
    params = tuple(map(sp.Rational, values))
    if not all(q.is_Rational for q in params):
        raise ValueError('Expected rational parameters')
    a, b = params[-2:]
    if kind == 'jordan':
        if a not in (-1, 1) or not b:
            raise ValueError('The sign must be 1 or -1 and V must be nonzero')
        return kind, a, b
    if kind == 'eighth' and params[0] not in (0, 2):
        raise ValueError('J must be 0 or 2')
    if not (a or b):
        raise ValueError('The projective coordinates cannot both vanish')
    scale = a or b
    return kind, *params[:-2], a/scale, b/scale


def indexed_key(p):
    return ('extra', 1) if p[0] == 'eighth' else (p[0], None)


def first_shift(p):
    a, b = p[-2:]
    if p[0] == 'jordan':
        return jordan(a, b)
    if p[0] == 'isolated':
        return G_ISO*torus(-3, a, b)
    return (G_2 if p[1] else G_0)*torus(-1, a, b)


def nakayama(p):
    a, b = p[-2:]
    if p[0] == 'jordan':
        return sp.diag(-J/b**2, b**2*Z)
    if p[0] == 'isolated':
        return torus(-3, a, b)**4/(a**2+3*b**2)**2
    return N


def linear_order(p):
    """Order of the linear Nakayama automorphism for rational inputs."""
    a, b = p[-2:]
    if p[0] == 'eighth':
        return 8
    if p[0] == 'jordan':
        return 4 if b**2 == 1 else 'infinite'
    if not a*b:
        return 1
    return 3 if a**2 in (b**2, 9*b**2) else 'infinite'


def _norm(p):
    a, b = p[-2:]
    return a**2+b**2


def compare(p, q):
    same = p[0] == q[0]
    if same and p[0] == 'eighth':
        geometric = p[1] == q[1]
        rational = geometric and bool(sp.sqrt(_norm(p)/_norm(q)).is_Rational)
        twist = rational
    else:
        geometric = rational = p == q
        twist = same
    return dict(indexed_isomorphism=same, geometric_graded_isomorphism=geometric,
                rational_graded_isomorphism=rational, rational_right_twist=twist)


@lru_cache(None)
def _indexed_edge(kind):
    return sp.ImmutableMatrix(representative(*indexed_key((kind,))))


def relations(p):
    return kron(I4, first_shift(p).inv())*_indexed_edge(p[0])


def kernel(m):
    """Kernel columns of a nonzero rational matrix."""
    v = primitive(m)
    return _kernel([v[j:j+m.cols] for j in range(0, len(v), m.cols)])


def top_line(r):
    """R tensor R intersect V tensor R tensor V in the ordinary frame."""
    if r.shape != (16, 6) or r.rank() != 6:
        raise ValueError('Expected six independent relation columns')
    products = kron(r, r)
    test = kron(I4, kernel(r.T).T, I4)*products
    if not any(test):
        raise ValueError('The degree-four intersection is not a line')
    basis = kernel(test)
    if basis.cols != 1:
        raise ValueError('The degree-four intersection is not a line')
    return primitive(products*basis)


def window(p):
    return top_line(relations(p))


def describe(p):
    result = dict(kind=p[0], parameters=list(map(str, p[1:])),
                  linear_nakayama_order=linear_order(p))
    if p[0] == 'eighth':
        result.update(fixed_relations=int(p[1]), norm_square_class=str(_norm(p)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--isolated', nargs=2, metavar=('A', 'B'))
    choice.add_argument('--jordan', nargs=2, metavar=('E', 'V'))
    choice.add_argument('--eighth', nargs=3, metavar=('J', 'A', 'B'))
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--compare', nargs='+', metavar='PARAM')
    action.add_argument('--export', choices=('edge', 'window', 'nakayama'))
    args = parser.parse_args()
    kind = next(q for q in ('isolated', 'jordan', 'eighth') if getattr(args, q))
    try:
        p = datum(kind, *getattr(args, kind))
        if args.export == 'window':
            result = window(p)
        elif args.export:
            result = list(map(str, (relations if args.export == 'edge' else nakayama)(p)))
        elif args.compare:
            result = compare(p, datum(kind, *args.compare))
        else:
            result = describe(p)
        print(json.dumps(result))
    except (ValueError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
