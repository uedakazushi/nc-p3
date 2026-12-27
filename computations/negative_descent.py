"""The exchange chart of Q_{4,2}: first edge, class coordinates and descent.

The five coefficients are a,b,c,d,z with [a:b:c:d] projective.
The descent routine uses K = QQ and L = QQ(sqrt(delta)).  A successful
norm witness gives an explicit rational representative of the geometric
class, even when the original relation space is not rational.
"""
from __future__ import annotations

import argparse
import json

import sympy as sp

from component_charts import (Chart, edge_chart, edge_ranks, polynomial_relations,
                              tangent_and_orbit)
from finite_rank_recognition import recognize
from indexed_comparison import primitive
from verify_klein_elliptic_completion import gram_twist
from verify_negative_component_point_graph import a, b, c, d, evaluation, sample, x, z


PARAMS = a, b, c, d, z
PERM = sp.eye(4)[[1, 0, 3, 2], :]
EVAL = evaluation()
M = sp.Matrix.hstack(*(EVAL[i, :].jacobian(x).T.reshape(16, 1) for i in range(6)))


def _matrices(k, scale):
    return (sp.diag(k, k, 1/scale, 1)*PERM,
            sp.diag(k, scale*k, 1, 1)*PERM)


def _columns(k, scale):
    return sp.diag(sp.Matrix([[0, 1/scale], [1, 0]]),
                   sp.Matrix([[0, 1], [1/scale, 0]]), k, k)


def _edge(values):
    return M.xreplace(dict(zip(PARAMS, values, strict=True)))


def _plain_rationals(values):
    result = tuple(sp.Rational(x) for x in values)
    if not all(y.is_Rational for y in result):
        raise ValueError('Expected rational numbers')
    return result


def _zero(x):
    return sp.expand(x) == 0


def coordinates(values):
    """Finite quotient on the entire z D (z-1) != 0 chart, including z=-1."""
    a0, b0, c0, d0, zz = (x if isinstance(x, sp.Expr) else sp.Rational(x) for x in values)
    det = sp.expand(a0*d0-b0*c0)
    if _zero(zz*det*(zz-1)):
        raise ValueError('Outside this chart: z, det(A), and z-1 must be nonzero')
    p, q, r, t = a0+d0, a0-d0, zz*b0+c0, zz*b0-c0
    X, Y = r+p, r+zz*p
    N = 4*zz*det
    w, B = (zz*X**2+Y**2)/N, (zz*q**2+t**2)/N
    return tuple(sp.expand(sp.radsimp(sp.cancel(v))) for v in
                 (zz+1/zz, X*Y/N, (zz*p**2-r**2)/N, B**2, (zz+1)*w*B/zz))


def _regular_key(key):
    s, u, v, h, j = key
    G, M0 = (s-2)*v**2+4*u**2, (s+2)*h
    assert _zero(j**2-G*M0)
    exceptional = (_zero(j-M0) and _zero(h-v**2+2*v-(s+2)/4)
                   and any(_zero(v+i*u-(s+2)/4) for i in (-1, 1)))
    return not exceptional


def describe(values):
    return _describe_key(coordinates(values))


def _describe_key(key):
    s, u, v, h, j = key
    G, M0 = (s-2)*v**2+4*u**2, (s+2)*h
    exceptional = not _regular_key(key)
    result = dict(key=list(map(str, key)), regular=not exceptional)
    if not exceptional:
        result.update(geometric_period=1 if _zero(u) else 2, walsh=_zero(j-G) and _zero(j-M0))
    return result


def rational_chart():
    """Fix a=5 in the dense four-parameter slice."""
    return Chart('C-', {k: sample[k] for k in (b, c, d, z)}, M.subs(a, 5), None)


def _fixed_frame(g, root):
    vectors = []
    for i in (0, 2):
        e = sp.eye(4)[:, i]
        vectors.extend((e+g[:, i], root*(e-g[:, i])))
    return sp.Matrix.hstack(*vectors)


def _normalized(edge):
    reduced, pivots = edge.T.rref()
    assert len(pivots) == 6
    result = reduced.T.applyfunc(lambda x: sp.expand(sp.radsimp(x)))
    assert all(x.is_Rational for x in result)
    return result


def transpose_representative(s, b_sum, b_ratio, d_over_a, *, window=False):
    """One rational edge over the intermediate quotient by A -> transpose(A)."""
    s, b_sum, b_ratio, dd = _plain_rationals((s, b_sum, b_ratio, d_over_a))
    if s**2 == 4:
        raise ValueError('The transpose slice requires s different from 2 and -2')
    root = sp.sqrt(s**2-4)
    zz = (s+root)/2
    values = sp.S.One, (b_sum+b_ratio*root)/2, (b_sum-b_ratio*root)/2, dd, zz
    coords = tuple(sp.expand(sp.radsimp(v)) for v in coordinates(values))
    if not _regular_key(coords):
        raise ValueError('Exceptional exchange line')
    left = sp.diag(*([1+1/zz]*3+[1]))
    right = _fixed_frame(PERM, root)
    if window:
        third = sp.diag(1, 1, root, 1-zz)
        fourth = _fixed_frame(sp.diag(1, 1, -1, -1)*PERM, root)
        return _window(values, left, right, third, fourth)
    return _normalized(sp.kronecker_product(left.inv(), right.inv())*_edge(values))


def norm_family(delta, scale, pair):
    """a=x+y*root, b=u+v*root, c=z*bar(b), d=bar(a)."""
    delta, scale = _plain_rationals((delta, scale))
    root = sp.sqrt(delta)
    if root.is_Rational or not delta or scale in (0, 1, -1):
        raise ValueError('Choose a nonsquare delta and a scale different from 0, 1 and -1')
    x0, y0, u0, v0 = _plain_rationals(pair)
    values = (x0+y0*root, u0+v0*root, scale*(u0-v0*root), x0-y0*root, scale)
    p, q, r, t = 2*x0, 2*y0*root, 2*scale*u0, 2*scale*v0*root
    if not q*t or not (p or r) or _zero(t**2+scale*q**2):
        raise ValueError('Outside the indicated stabilizer-four locus')
    if not describe(values)['regular']:
        raise ValueError('Exceptional exchange line')
    return values


def norm_representative(delta, scale, pair, witness, *, window=False):
    """A rational six-plane given a solution m^2 - delta*n^2 = z."""
    values = norm_family(delta, scale, pair)
    delta, scale = _plain_rationals((delta, scale))
    root = sp.sqrt(delta)
    m, n = _plain_rationals(witness)
    if m*m-delta*n*n != scale:
        raise ValueError('The supplied pair does not have norm z')
    w = m+n*root
    L, R = _matrices(w/scale, scale)
    left = _fixed_frame(w*L, root)
    right = _fixed_frame(R, root)
    values = tuple(sp.expand(w*x) for x in values[:4])+(scale,)
    if window:
        fourth = _fixed_frame(sp.diag(w, w/scale, 1, 1)*PERM, root)
        return _window(values, left, right, left, fourth)
    source = _edge(values)
    edge = (sp.kronecker_product(left.inv(), right.inv())*source).applyfunc(sp.expand)
    result = _normalized(edge)
    lifted = (sp.kronecker_product(left, right)*result).applyfunc(sp.expand)
    assert _span_contains(source, lifted)
    return result


def _gram(values):
    a0, b0, c0, d0, zz = values
    matrix = sp.Matrix([[a0, b0], [c0, d0]])
    return gram_twist(matrix, -matrix, zz, sp.S.NegativeOne)[0]


def _window(values, first, second, third, fourth):
    """Four fixed letter frames give a rational top line."""
    left = sp.kronecker_product(first.inv(), second.inv()).applyfunc(sp.expand)
    right = sp.kronecker_product(third.inv(), fourth.inv()).applyfunc(sp.expand)
    w = (left*_gram(values).applyfunc(sp.expand)*right.T).applyfunc(sp.expand)
    nonzero = next(x for x in w if x)
    rational = (w/nonzero).applyfunc(lambda x: sp.expand(sp.radsimp(x)))
    assert all(x.is_Rational for x in rational)
    return sp.Matrix(16, 16, primitive(rational))


def _span_contains(source, lifted):
    pivots = [0, 5, 1, 4, 2, 3]
    change = (source[pivots, :].inv()*lifted[pivots, :]).applyfunc(sp.cancel)
    return all(sp.cancel(x) == 0 for x in source*change-lifted)


def _quartic_bases(h, y, v):
    """Columns fixed by the three commuting semilinear involutions."""
    eta = h-1/h

    def signed(u):
        return sp.Matrix([[1, u], [1, -u]])

    def swap(q):
        return sp.Matrix([[1+q, v*(1-q)], [1+1/q, v*(1-1/q)]])

    return (sp.diag(1/h, 1/h, 1/h, 1)*sp.diag(signed(y), signed(v)),
            sp.diag(swap(1/h), signed(y*eta)),
            sp.diag(signed(y), sp.diag(eta, h*eta)*signed(v)),
            sp.diag(swap(h), eta*signed(y/eta)))


def _quartic_values(h, r, y, v):
    zz = h**2
    x, t = (r-2)/(1+zz), v/(1-zz)
    return (1+y)/2, (x+t)/2, zz*(x-t)/2, (1-y)/2, zz


def quartic_coordinates(rho, r, y2, v2):
    """Quotient values in the rational extension of degree four."""
    rho, r, y2, v2 = (x if isinstance(x, sp.Expr) else sp.Rational(x)
                      for x in (rho, r, y2, v2))
    m = rho**2
    xi = 4-m
    if not m*xi*y2*v2:
        raise ValueError('The quartic chart requires rho*(rho^2-4)*Y2*V2 != 0')
    q = (r-2)**2/m
    d4 = 1-q-y2-v2/xi
    if not d4:
        raise ValueError('The quartic chart requires det(A) != 0')
    b0 = (y2-v2/xi)/d4
    return m-2, (r-1+q)/d4, (1-q)/d4, b0**2, b0*(r*r-xi)/d4


def _clean(x):
    return sp.expand(sp.radsimp(sp.expand(x)))


def quartic_representative(rho, r, y2, v2, *, window=False):
    """Explicit descent on k(h+1/h,R,Y^2,V^2), allowing split square roots."""
    rho, r, y2, v2 = _plain_rationals((rho, r, y2, v2))
    if not _regular_key(quartic_coordinates(rho, r, y2, v2)):
        raise ValueError('Exceptional exchange line')
    h = (rho+sp.sqrt(rho**2-4))/2
    y, v = sp.sqrt(y2), sp.sqrt(v2)
    a0, b0, c0, d0, zz = _quartic_values(h, r, y, v)
    values = tuple(_clean(y*v*x) for x in (a0, b0, c0, d0))+(_clean(zz),)
    g = [B.inv().applyfunc(_clean) for B in _quartic_bases(h, y, v)]
    left = sp.kronecker_product(*g[:2]).applyfunc(_clean)
    right = sp.kronecker_product(*g[2:]).applyfunc(_clean)
    w = (left*_gram(values).applyfunc(_clean)).applyfunc(_clean)*right.T
    result = (_clean(1/zz-1)*w).applyfunc(_clean)
    assert all(x.is_Rational for x in result)
    if window:
        return sp.Matrix(16, 16, primitive(result))
    return _normalized(result)


def verify():
    # Two identities of six-column matrices over the rational function field.
    k = sp.Symbol('k')
    L, R = _matrices(k, z)
    new = _edge((z*k*k*d, k*k*c, b*z*z*k*k, z*k*k*a, z))
    assert all(sp.cancel(x) == 0 for x in sp.kronecker_product(L, R)*M-new*_columns(k, z))
    L2, R2 = _matrices(1/(z*k), z)
    assert (L*L2).applyfunc(sp.cancel) == sp.eye(4)/z
    assert (R*R2).applyfunc(sp.cancel) == sp.eye(4)
    transpose = _edge((a, c, b, d, 1/z))
    basis = z*sp.diag(-sp.eye(4)[[2, 3, 0, 1], :], sp.eye(2)[[1, 0], :])
    transpose_change = sp.kronecker_product(sp.diag(z, z, z, 1), PERM)
    assert all(sp.cancel(x) == 0 for x in transpose_change*M-transpose*basis)
    A = sp.Matrix([[a, b], [c, d]])
    W = gram_twist(A, -A, z, sp.S.NegativeOne)[0]
    assert W[:, [0, 5, 1, 4, 2, 3]] == M
    # Lift both changes to the last two positions before descending.
    swapped = W.xreplace({a: z*k*k*d, b: k*k*c, c: b*z*z*k*k, d: z*k*k*a})
    last = sp.diag(z*k, k, 1, 1)*PERM
    assert (last*last.xreplace({k: 1/(z*k)})).applyfunc(sp.cancel) == sp.eye(4)
    full = sp.kronecker_product(L, R)*W*sp.kronecker_product(L, last).T
    assert all(sp.cancel(x) == 0 for x in full-k*k*swapped)
    third, fourth = sp.diag(1, 1, -1, -1/z), sp.diag(1, 1, -1, -1)*PERM
    full = transpose_change*W*sp.kronecker_product(third, fourth).T
    assert all(sp.cancel(x) == 0 for x in full+z*W.xreplace({z: 1/z, b: c, c: b}))
    base = W.subs(sample)
    assert recognize(base, as_only=True) is True
    assert tangent_and_orbit(base) == (64, 60)
    chart = rational_chart()
    assert edge_ranks(chart) == (30, 34)
    params, matrix = edge_chart(chart)
    assert len(params) == 34 and polynomial_relations(chart)[1] == 5
    assert matrix.xreplace({k: chart.base.get(k, 0) for k in params}) == M.subs(sample)
    print('C-: ranks 64 60 30 34, 34 variables, Pluecker degree at most 17')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument('--parameters', nargs=5, metavar=('A', 'B', 'C', 'D', 'Z'))
    choice.add_argument('--norm-family', nargs=6, metavar=('DELTA', 'Z', 'X', 'Y', 'U', 'V'))
    choice.add_argument('--transpose', nargs=4, metavar=('S', 'SUM', 'RATIO', 'D'))
    choice.add_argument('--quartic', nargs=4, metavar=('RHO', 'R', 'Y2', 'V2'))
    parser.add_argument('--witness', nargs=2, metavar=('M', 'N'))
    parser.add_argument('--export', choices=('edge', 'window'))
    args = parser.parse_args()
    if args.witness and not args.norm_family:
        parser.error('Specify --norm-family with --witness')
    try:
        window = args.export == 'window'
        if args.parameters:
            values = _plain_rationals(args.parameters)
            result = describe(values)
            if args.export:
                if not result['regular']:
                    raise ValueError('Exceptional exchange line')
                result = (sp.Matrix(16, 16, primitive(_gram(values))) if window else _edge(values))
        elif args.norm_family:
            delta, scale, *pair = args.norm_family
            if args.export or args.witness:
                if not args.witness:
                    raise ValueError('Specify a norm witness to export a rational representative')
                result = norm_representative(delta, scale, pair, args.witness, window=window)
            else:
                result = describe(norm_family(delta, scale, pair))
                result['required_norm'] = dict(delta=delta, z=scale)
        elif args.quartic:
            values = _plain_rationals(args.quartic)
            result = (quartic_representative(*values, window=window) if args.export
                      else _describe_key(quartic_coordinates(*values)))
        elif args.transpose:
            result = transpose_representative(*args.transpose, window=window)
        elif args.export:
            parser.error('Specify parameters for export')
        else:
            verify()
            return
        if isinstance(result, sp.MatrixBase):
            result = list(map(int if window else str, result))
        print(json.dumps(result))
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
