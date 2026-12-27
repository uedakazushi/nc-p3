"""Rational first edges and four-windows on H_6, X_6 and Eq_5.

The mixed, extra and isolated labels denote the harmonic six-line (H_6),
cross-ratio six-line (X_6) and equianharmonic five-line (Eq_5) components.

The mixed parameter is a^2 + a^(-2). The extra parameter is b. At b=-1
there are two classes: use --extra -1 for the closed one and --jordan for
the other one. The output coordinates are in lexicographic order.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from component_charts import Chart, polynomial_relations, word
from indexed_comparison import primitive


I = sp.eye(2)
X = I[[1, 0], :]
Z = sp.diag(1, -1)
J = Z*X
K = kron(J, J)
SWAP = sp.eye(4)[[0, 2, 1, 3], :]
T, S = sp.symbols('t s')


def split_edge(f):
    """A graph X0 Y1 -> Y0 X1, with output ordered by X1 then Y0."""
    edge = sp.zeros(16, 6)
    edge[0, 0] = edge[5, 0] = edge[10, 1] = edge[15, 1] = 1
    for i, j in product(range(2), repeat=2):
        edge[4*i+2+j, 2+2*i+j] = 1
        for k, l in product(range(2), repeat=2):
            edge[4*(2+l)+k, 2+2*i+j] = f[2*k+l, 2*i+j]
    return edge


def split_window(f, r, d, inverse=None):
    """The six colour blocks, with pure matrices r and d at position 2."""
    p = f.inv() if inverse is None else inverse
    w = sp.zeros(16, 16)
    for i, j, k, l in product(range(2), repeat=4):
        w[4*i+2+j, 4*k+2+l] = p[2*i+j, 2*k+l]
        w[4*(2+j)+i, 4*(2+l)+k] = f[2*i+j, 2*k+l]
        if i == j:
            w[4*i+j, 4*(2+k)+2+l] = d[k, l]
            w[4*(2+i)+2+j, 4*k+l] = r[k, l]
    for i, j in product(range(2), repeat=2):
        w[4*i+2+j, 4*(2+j)+i] = 1
        w[4*(2+j)+i, 4*i+2+j] = 1
    return w


def change_frames(w, frames):
    g, h, i, j = (a.inv().applyfunc(sp.cancel) for a in frames)
    return kron(g, h)*w*kron(i, j).T


def _swap_basis(t):
    return I.row_join(t*I).col_join(J.row_join(-t*J))


def mixed_blocks(q, c, scale):
    a = Matrix([[0, q], [1, 0]])
    m = Matrix([[q, c], [c, 1]])
    f = -kron(J, I)*sp.diag(a, I)*kron(I, m.T)
    return f, scale*sp.diag(q, 1), Matrix([[0, -1], [-1/q, 0]])/scale


def mixed_data(t):
    q = (1+t)/(1-t)
    b = Matrix([[1, t], [1, -t]])
    frames = (sp.diag(b, b), sp.diag(Z*b, (1-t)*b),
              sp.diag(Z*b, (1+t)*b), sp.diag(b, b))
    return mixed_blocks(q, 1, t/q), frames


def exceptional_data(m, t):
    """On either exceptional class, prescribe the quadratic field of the singletons."""
    q = -sp.Rational(m)/2
    c = (1+t)/(1-t) if q == 1 else -sp.S.One
    b = Matrix([[1, t], [1, -t]])
    frames = (sp.diag(b, b), sp.diag(Z*b, (1+q/c)*b),
              sp.diag(Z*b, (1+q*c)*b), sp.diag(b, b))
    return mixed_blocks(q, c, 1-1/c), frames


def extra_data(t):
    f = Matrix([[1-t, 0, 0, 0], [t-1, 1, 0, -1],
                [t-1, 0, (1-t)/(1+t), (t-1)/(1+t)], [0, 0, 0, 1/(1+t)]])
    r = Matrix([[-1, 1], [-1-t, 1]])
    d = Matrix([[1, 1-t], [-1, -1]])
    return (f, r, d), (_swap_basis(t),)*4


def boundary_blocks(u, v):
    """uv=0 with one nonzero coordinate gives the nonclosed Jordan class."""
    f = Matrix([[-u, 1, u, -1], [1, -v, 1, -v], [-u, -1, -u, -1], [1, v, -1, -v]])
    return f, -J, (u*v-1)/(u*v+1)*Z


def isolated_data(h):
    op = Matrix([[3-3*h, 0, 0, h+3], [18-12*h, 3*h+3, 3*h-9, 6],
                 [18-12*h, 3*h-9, 3*h+3, 6], [27+9*h, 0, 0, 3-3*h]])/12
    r = Matrix([[2, 0], [3+h, -1-h]])/2
    d = Matrix([[h-1, h-3], [0, 2]])/2
    inverse = SWAP*op.xreplace({h: -h})*SWAP*K
    return (K*op, r, d, inverse), (_swap_basis(h),)*4


def _reduce_even(poly):
    terms = sp.Poly(poly, T).terms()
    assert all(n % 2 == 0 for (n,), _ in terms)
    return sum(c*S**(n//2) for (n,), c in terms)


@lru_cache(None)
def _even(x):
    a, b = sp.fraction(sp.cancel(x))
    return _reduce_even(a)/_reduce_even(b)


@lru_cache(None)
def regular_window(component):
    """Symbolic in s=t^2, without taking any square root on specialization."""
    blocks, frames = {'mixed': mixed_data, 'extra': extra_data}[component](T)
    w = change_frames(split_window(*blocks), frames)
    return sp.ImmutableMatrix(w.applyfunc(_even))


@lru_cache(None)
def _modulo(x):
    a, b = sp.fraction(sp.cancel(x))
    return sp.rem(a*sp.invert(b, T**2+3, T), T**2+3, T)


@lru_cache(None)
def isolated_window():
    blocks, frames = isolated_data(T)
    w = change_frames(split_window(*blocks), frames).applyfunc(_modulo)
    assert all(x.is_Rational for x in w)
    return sp.ImmutableMatrix(w)


@lru_cache(None)
def _exceptional_window(m):
    blocks, frames = exceptional_data(m, T)
    w = change_frames(split_window(*blocks), frames)
    return sp.ImmutableMatrix(w.applyfunc(_even))


def _rational(x):
    q = sp.Rational(x)
    if not q.is_Rational:
        raise ValueError('Expected a rational parameter')
    return q


def key(component, value=None):
    """Use one name for the common closed class and keep Jordan separate."""
    if component in ('isolated', 'jordan') and value is None:
        return component, None
    if component not in ('mixed', 'extra') or value is None:
        raise ValueError('Expected mixed or extra with one parameter, or isolated or jordan')
    value = _rational(value)
    if component == 'extra':
        if not value:
            raise ValueError('b=0 has no regular specialization')
        if value == -1:
            return 'mixed', sp.Integer(2)
    return component, value


def describe(component, value=None):
    name, v = key(component, value)
    result = dict(component=name, parameter=None if v is None else str(v),
                  geometric_period=2 if name == 'extra' and v != 1 else 1,
                  closed=name != 'jordan')
    if name == 'mixed' and v == 2:
        result['also'] = dict(component='extra', parameter='-1')
    if name == 'jordan':
        result['closed_limit'] = dict(component='mixed', parameter='2')
    return result


def representative(component, value=None, *, window=False, order_square=None):
    name, v = key(component, value)
    if order_square is not None:
        if name != 'mixed' or v not in (2, -2):
            raise ValueError('Use an ordering square only at m = 2 or -2')
        delta = _rational(order_square)
        if not delta:
            raise ValueError('The ordering square must be nonzero')
        if sp.sqrt(delta).is_Rational:
            w = split_window(*mixed_blocks(-v/2, 0, sp.S.One))
        else:
            w = _exceptional_window(v).xreplace({S: delta})
    elif name == 'isolated':
        w = isolated_window()
    elif name == 'jordan':
        w = split_window(*boundary_blocks(sp.S.One, sp.S.Zero))
    elif name == 'mixed' and v in (2, -2):
        w = split_window(*mixed_blocks(-v/2, 0, sp.S.One))
    else:
        s = (v+2)/(v-2) if name == 'mixed' else -v
        w = regular_window(name).xreplace({S: s})
    assert all(x.is_Rational for x in w)
    if window:
        return Matrix(16, 16, primitive(w))
    reduced, pivots = w.T.rref()
    assert len(pivots) == 6
    return reduced[:6, :].T


def ordered_edge(component, s=S):
    """Six relations in the fixed bases on the two dense charts."""
    e = word
    if component == 'mixed':
        cols = [e(0, 1)+e(1, 0), e(0, 2)-2*e(2, 0)+e(2, 1)-e(3, 0),
                e(0, 3)-s*e(2, 0)-e(3, 1), e(1, 2)-s*e(2, 0)+2*e(2, 1)+e(3, 1),
                e(1, 3)+s*(e(2, 1)+e(3, 0)), e(2, 2)+e(3, 3)/s]
    elif component == 'extra':
        y = e(2, 2)+e(3, 3)
        v = -e(1, 2)+2*e(2, 0)+e(3, 0)+2*e(3, 1)
        cols = [e(0, 0)-e(2, 2)/s, e(0, 1)+e(1, 0)+v-(2*y+e(2, 3)+e(3, 2))/s,
                e(0, 2)+e(2, 0)+2*e(3, 1)-2*y/s,
                e(0, 3)+s*e(1, 0)+v-e(2, 1)-e(3, 2)+2*(s-2)*y/s,
                e(1, 1)+(2*e(2, 2)+e(3, 3))/s, e(1, 3)-e(3, 1)+2*y/s]
    elif component == 'isolated':
        return representative('isolated')
    else:
        raise ValueError('No dense chart of this name')
    return Matrix.hstack(*cols)


def chart(name):
    return Chart(name, {} if name == 'isolated' else {S: 2}, ordered_edge(name), None)


def edge_chart(name):
    """A finite-degree slice on a dense open set, with fixed rows on the torus."""
    c = chart(name)
    source, degree = polynomial_relations(c)
    if not c.base:
        source = Matrix.hstack(*(Matrix(16, 1, primitive(col)) for col in source.columnspace()))
    left = {(0, 0): 1, (0, 2): 0}
    if name == 'mixed':
        left.update({(0, 1): 0, (0, 2): 1})
    variables = list(c.base)

    def entry(slot, i, j, fixed):
        if (i, j) in fixed:
            return fixed[i, j]
        u = sp.Symbol(f'g{slot}{i}{j}')
        variables.append(u)
        return u+int(i == j)

    g = Matrix(4, 4, lambda i, j: entry(0, i, j, left))
    h = Matrix(4, 4, lambda i, j: entry(1, i, j, {(0, 0): 1}))
    return tuple(variables), kron(g, h)*source, degree+12


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--mixed', metavar='A')
    choice.add_argument('--extra', metavar='B')
    choice.add_argument('--jordan', action='store_true')
    choice.add_argument('--isolated', action='store_true')
    parser.add_argument('--export', choices=('edge', 'window'))
    parser.add_argument('--order-square', help='at m = 2 or -2, prescribe the ordering extension')
    args = parser.parse_args()
    name = next(x for x in ('mixed', 'extra', 'jordan', 'isolated') if getattr(args, x))
    value = getattr(args, name) if name in ('mixed', 'extra') else None
    try:
        if args.export:
            window = args.export == 'window'
            w = representative(name, value, window=window, order_square=args.order_square)
            result = list(map(int if window else str, w))
        elif args.order_square:
            parser.error('An ordering square requires --export')
        else:
            result = describe(name, value)
        print(json.dumps(result))
    except (ValueError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
