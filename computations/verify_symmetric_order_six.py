"""Symmetrizable AS edges with a projective symmetry of order six.

Coordinates of the commutative quadratic CI use X, Y, Z, W. The group
computations are optional. The identities of the proof are over Q, Q(t),
or a quadratic cyclotomic field and do not use sample-point interpolation.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, product

import sympy as sp

from verify_symmetric_high_orders import (A, B, C, D, VARS, X, Y, Z, W, element_orders,
                                          rank_two, relations, tangent)

T, O, L = sp.symbols('t o l')
ROOT = O**2+O+1


def forms(family, value):
    """Use None for the additional (*) entry in each row."""
    b, d = (0, 1) if value is None else (1, value)
    if family == 1:
        return [X**2-W**2, Y**2-b*X*Z, Z**2-Y*W, X*W-d*Y*Z]
    if family == 2:
        return [X**2-b*Z*W, Y**2-W**2+d*X*Z, Z**2-X*W, Y*W]
    if family == 3:
        return [X**2-b*Z*W, Y**2-X*Z, Z**2-X*W, W**2-d*X*Z]
    raise ValueError('Unknown row')


def weights():
    x, y, z, w = [sp.Matrix(p[1:]) for p in sp.eye(4).tolist()]
    r = (z+w-2*x, x+w-2*z, x+z-2*w)
    for i, fixed, others in [(1, 2*(w-x), (x+z-2*y, y+w-2*z, y+z-x-w)),
                              (2, 2*(w-y), r), (3, x+z-2*y, r)]:
        assert sum(others, sp.zeros(3, 1)) == sp.zeros(3, 1)
        assert all(abs(sp.Matrix.hstack(fixed, a, b).det()) == 6 for a, b in combinations(others, 2))
        a = (0, 1, 2, 3 if i == 1 else 4)
        assert {(u, v) for u, v in product((1, 5), range(6))
                if {(u*j+v) % 6 for j in a} == set(a)} == {(1, 0), (5, 3 if i == 1 else 2)}
        for t in [None, T]:
            degrees = []
            for q in forms(i, t):
                vals = {sum(v*j for v, j in zip(a, term)) % 6 for term in sp.Poly(q, *VARS).monoms()}
                assert len(vals) == 1
                degrees.append(vals.pop())
            assert (sum(degrees)-sum(a)) % 6 == (3, 4, 1)[i-1]
    print('Weights, all coefficient minors and top characters')


def blocks():
    h = sp.Matrix(4, 4, sp.symbols('a:16'))
    eye = sp.eye(4)
    for family, extra in enumerate([sp.diag(1, 0, 1, 0), eye[:, 3]*eye[1, :], eye[:, 1]*eye[1, :]], 1):
        f = forms(family, T)
        fixed = [q for q in f if not q.has(T)]
        equations = []
        for q in fixed:
            m = h*sp.hessian(q, VARS)
            equations.extend(m[i, j]-m[j, i] for i, j in combinations(range(4), 2))
        system = sp.Matrix(equations).jacobian(list(h))
        assert system.rank() == 14
        assert system*extra.reshape(16, 1) == system*eye.reshape(16, 1) == sp.zeros(18, 1)
        last = extra*sp.hessian(next(q for q in f if q.has(T)), VARS)
        if family < 3:
            assert any(e and not e.has(T) for e in last-last.T)
        else:
            assert last == last.T
        assert tangent(forms(family, None)) == (15, 2 if family == 3 else 1)
    print('Common orthogonal blocks in the three rows and the three endpoints')


def reduce_root(expr):
    return sp.rem(sp.expand(expr), ROOT, O)


def rank_charts():
    for i in (1, 2):
        rows = rank_two(forms(i, T))
        if i == 1:
            p, u, v = (1, 0, 0, 0), (1, -4*O**2, 4*O, 0), (1, -T*O**2, T*O, L)
            square = T-4
            line = (A, 0, 0, D)
        else:
            p, u, v = (0, 0, 0, 1), (-O, 0, O**2, 0), (T*O**2/2, 1, T*O/2, L)
            square = -(T+8)/2
            line = (0, B, 0, D)
        for q in rows:
            for point in (p, u, v):
                e = reduce_root(q.subs(dict(zip((A, B, C, D), point))))
                assert not sp.rem(e, L**2-square, L)
            assert not q.subs(dict(zip((A, B, C, D, T), (*line, 0))))
        # At the two collisions check the reduced points left over.
        jac = sp.Matrix(rows).jacobian([A, B, C, D])
        at_p = jac.subs(dict(zip((A, B, C, D), p)))
        g = sp.gcd_list([e for k in combinations(range(10), 3)
                         for j in combinations(range(4), 3) if (e := at_p.extract(k, j).det())])
        assert not sp.rem(T**6, g, T)
        if i == 2:
            assert jac.subs({A: -1, B: 0, C: 1, D: 0}).rank() == 3
    print('Rank-two points and lines, including t=4 and t=-8')


def interpolation():
    r = sp.Symbol('r')
    a, b, c, d = VARS
    p = (1, 0, 0, 0)
    u = (1, 1, 1, 0)
    v = (1, r, r, 1)
    qp = a**2-b*c+(r**2-1)*d**2
    qu = (b*c-r**2*d**2+(b**2+c**2-r*a*(b+c))/(1-r))/3
    qv = (d**2+(a*(b+c)-b**2-c**2)/(r*(1-r))+d*(a+(b+c)/r))/6
    points, quadrics = [p], [qp]
    for pt, q in [(u, qu), (v, qv)]:
        for sign in ([1] if pt == u else [1, -1]):
            for j in range(3):
                points.append((1, pt[1]*O**((-j) % 3), pt[2]*O**j, pt[3]*sign))
                quadrics.append(q.subs({b: b*O**j, c: c*O**((-j) % 3), d: sign*d}))
    matrices = [sp.hessian(q, VARS)/2 for q in quadrics]
    values = {}

    def polar(i, j):
        if (i, j) not in values:
            values[i, j] = sp.cancel(reduce_root((sp.Matrix(points[i]).T*matrices[i]*sp.Matrix(points[j]))[0]))
        return values[i, j]

    for i, m in enumerate(matrices):
        for j, pt in enumerate(points):
            assert sp.cancel(reduce_root((sp.Matrix(pt).T*m*sp.Matrix(pt))[0])) == int(i == j)
    colors = [sp.factor(reduce_root(polar(i, j)*polar(j, i)))
              for i, j in ((0, 1), (0, 4), (1, 2), (1, 4), (4, 7))]
    expected = [r/(3*(r-1)), (r-3)/(12*(r-1)), 1/(4*(r-1)**2), (r+4)/18, sp.Rational(1, 36)]
    assert all(not sp.cancel(x-y) for x, y in zip(colors, expected))
    alpha, beta, *rest = colors
    num = [sp.fraction(sp.cancel((x-alpha)*(x-beta)))[0] for x in rest]
    assert sp.Poly(sp.gcd(num[0], num[1]), r).monic().as_expr() == sp.expand((r-4)*(r+sp.Rational(1, 2)))
    assert sp.Poly(sp.gcd(num[1], num[2]), r).monic().as_expr() == r-4
    print('Ten interpolating quadrics and five pair values, exceptional t=-2,16')


def exceptional():
    eye = sp.eye(4)
    c, j = sp.diag(1, O, O**2, 1), sp.diag(1, -1, 1, -1)
    r = eye[:, [3, 2, 1, 0]]
    h = sp.Matrix([[1, 0, 2, 0], [0, 1, 0, -1], [1, 0, -1, 0], [0, -2, 0, -1]])
    f = forms(1, -2)
    action = sp.Matrix([[1, -4, 4, 0], [-1, 1, 2, 0], [1, 2, 1, 0], [0, 0, 0, -3]])
    assert sp.Matrix(f).subs(dict(zip(VARS, h*sp.Matrix(VARS))), simultaneous=True).applyfunc(sp.expand) == action*sp.Matrix(f)
    assert h.det() == 9 and action.det() == 81
    assert h*j == j*h and r*j == -j*r and h*r == -r*h
    a, b, d = r, c*r, h*r
    for m in [a**2, b**2, d**2, (a*b)**3, (b*d)**3, (a*d)**2]:
        m = m.applyfunc(reduce_root)
        assert m[0, 0] and m == eye*m[0, 0]
    assert ((h*c*r)**4).applyfunc(reduce_root) == -9*eye
    assert h**4 == 9*eye
    points = [f[0]] + [f[0]-4*O**((-i) % 3)*f[1]+4*O**i*f[2] for i in range(3)]
    points = [sp.hessian(q, VARS).applyfunc(reduce_root) for q in points]
    for g, perm in ((c, [0, 2, 3, 1]), (r, [0, 1, 3, 2]), (h, [1, 0, 3, 2])):
        for q, image in zip(points, perm):
            moved = (g.T*q*g).applyfunc(reduce_root)
            assert moved[0, 0] and (2*moved-moved[0, 0]*points[image]).applyfunc(reduce_root) == sp.zeros(4)
    linear = [W-2*O**i*X-2*O**((-i) % 3)*Z for i in range(3)]
    linear += [-3*W/2+s*L*Y for s in (1, -1)]
    assert not reduce_root(sum(linear))
    q0, q1, q2, q3 = forms(2, sp.Rational(32, 5))
    average = sum(x**2 for x in linear[3:])/2-sum(x**2 for x in linear[:3])/3
    assert not sp.rem(reduce_root(average+5*q1/4), 4*L**2+5, L)
    assert not sp.expand(linear[3]**2-linear[4]**2+6*L*q3)
    for power, expect in ((1, q0), (2, q2)):
        assert not reduce_root(sum(O**(power*i)*x**2 for i, x in enumerate(linear[:3]))-12*expect)
    print('C2 x S4 at -2, transposition relations and five squares at 32/5')


def counts(family, t):
    """Counts of elements by projective and linear Nakayama orders."""
    if (family, t) == (1, -2):
        return {(1, 2): 1, (2, 1): 10, (2, 2): 9, (3, 6): 8, (4, 1): 6, (4, 2): 6, (6, 3): 8}
    if (family, t) == (1, 16):
        return {(1, 2): 1, (2, 1): 10, (2, 2): 15, (3, 6): 20, (4, 2): 30, (5, 10): 24, (6, 3): 20}
    if (family, t) == (2, sp.Rational(32, 5)):
        return {(1, 2): 1, (2, 2): 25, (3, 6): 20, (4, 2): 30, (5, 10): 24, (6, 6): 20}
    values = Counter({(1, 2): 1, (2, 2 if family == 2 else 1): 1, (3, 6): 2, (6, 6 if family == 2 else 3): 2})
    if t is not None:
        values[2, 2] += 3
        values[2, 2 if family == 2 else 1] += 3
    return values


def groups():
    from cyclic_five import _order_five, _parameters, _web
    from flint import fmpq
    from verify_edge_etale import check_pair, direct

    for family in (1, 2, 3):
        base = forms(family, 1)
        assert not sp.groebner(base, *VARS).is_zero_dimensional
        extra = {1: [4, -2, 16], 2: [-8, sp.Rational(32, 5)], 3: []}[family]
        for t in [None, 0, 2, *extra]:
            f = forms(family, t)
            assert sp.groebner(f, *VARS).is_zero_dimensional
            assert tangent(f) == (15, 2 if family == 3 else 1)
            edge = relations(f)
            result = direct(edge, edge).record()
            check_pair(edge, edge, result)
            orders = element_orders(f, result)
            print('I'*family, t if t is not None else '*', result['count'], orders, flush=True)
            assert orders == counts(family, t)
            if result['count'] == 120:
                g, p = _order_five(result)
                s = _parameters(_web(edge), g, p)
                assert p.degree() == 24 and s == (fmpq(-16, 9) if family == 1 else 16)
                print('Order five', p.degree(), 'parameter', s, flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--groups', action='store_true')
    args = parser.parse_args()
    weights()
    blocks()
    rank_charts()
    interpolation()
    exceptional()
    if args.groups:
        groups()
