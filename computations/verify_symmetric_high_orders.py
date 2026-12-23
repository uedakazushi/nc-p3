"""Symmetric quadratic CIs with an element of order at least seven.

The lattice check also covers the lower orders five and six. All ideal
comparisons use rational coefficients. Optional Singular computations check
the diagonal solutions and their number against the original six-planes.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import gcd

import sympy as sp

X, Y, Z, W = VARS = sp.symbols('X Y Z W')
A, B, C, D = COEFFS = sp.symbols('A B C D')
MIXED = (X*Y, Y*Z, Y*W, Z*W)
PAIRS = tuple(combinations_with_replacement(range(4), 2))
MONOMIALS = tuple(VARS[i]*VARS[j] for i, j in PAIRS)


def canonical(weights, n):
    return min(tuple(sorted(k*(x-y) % n for x in weights))
               for y in weights for k in range(1, n) if gcd(k, n) == 1)


def lattice(n):
    candidates = {canonical(a, n) for a in combinations_with_replacement(range(n), 4)
                  if gcd(n, *(x-a[0] for x in a)) == 1}
    v = sp.eye(4)
    good = []
    for a in sorted(candidates):
        rows = [v.row(i)+v.row(j)-v.row(k)-v.row(l)
                for (i, j), (k, l) in combinations(PAIRS, 2)
                if (a[i]+a[j]-a[k]-a[l]) % n == 0]
        if rows and sp.Matrix.vstack(*rows).rank() == 3:
            good.append(a)
    return good


def seven():
    return [W**2, X**2-W*Y, Y**2-W*Z, Z**2-W*X]


def eight(m):
    return [X**2-W**2, Y**2-X*Z, Z**2-X*W, m]


def coefficients(q):
    f = sp.Poly(q, *VARS)
    return [f.coeff_monomial(t) for t in MONOMIALS]


def relations(forms):
    # Polar matrices of the forms are in the symmetric annihilator.
    matrix = sp.Matrix.hstack(*(sp.hessian(q, VARS).reshape(16, 1) for q in forms))
    t = sp.eye(16)
    alternating = [t[:, 4*i+j]-t[:, 4*j+i] for i, j in combinations(range(4), 2)]
    return sp.Matrix.vstack(*(v.T for v in sp.Matrix.hstack(matrix, *alternating).T.nullspace()))


def tangent(forms):
    """Orbit rank and dimension of the simultaneous self-adjoint space."""
    basis = sp.Matrix([coefficients(q) for q in forms])
    columns, equations = [], []
    annihilator = basis.nullspace()
    directions = sp.Matrix(4, 4, sp.symbols('a:16'))
    for q in forms:
        derivative = (sp.Matrix([q]).jacobian(VARS)*directions*sp.Matrix(VARS))[0]
        columns.extend((sp.Matrix([coefficients(derivative)])*v)[0] for v in annihilator)
        h = directions*sp.hessian(q, VARS)
        equations.extend(h[i, j]-h[j, i] for i, j in combinations(range(4), 2))
    orbit = sp.Matrix(columns).jacobian(list(directions)).rank()
    blocks = 16-sp.Matrix(equations).jacobian(list(directions)).rank()
    return orbit, blocks


def same_ideal(first, second, variables):
    def basis(forms):
        return sp.groebner(forms, *variables, domain=sp.QQ, order='lex').polys

    assert basis(first) == basis(second), (basis(first), basis(second))


def rank_two(forms):
    mat = sp.hessian(sum(a*q for a, q in zip(COEFFS, forms)), VARS)
    triples = list(combinations(range(4), 3))
    return [mat.extract(u, v).det() for u, v in combinations_with_replacement(triples, 2)]


def points():
    for m in MIXED:
        forms = eight(m)
        minors = rank_two(forms)
        assert tangent(forms) == (15, 2 if m == Z*W else 1)
        assert sp.groebner(forms, *VARS).is_zero_dimensional

        def chart(subs, expected):
            same_ideal([f.subs(subs) for f in minors], expected,
                       [t for t in COEFFS if t not in subs])

        if m == Z*W:
            cubic = 4*A**2*C + A*D**2 + C**3
            chart({B: 1}, [2*A+C*D, 2*C**2-D, D**2+1])
            # Where a 2-minor of the ternary block is nonzero, B vanishes.
            chart({B: 0}, [cubic])
            assert sp.groebner([cubic.diff(t) for t in (A, C, D)], A, C, D).is_zero_dimensional
        else:
            chart({B: 1}, [1])
            chart({A: 0, C: 1}, [1])
            if m == X*Y:
                chart({A: 1}, [4*B-D**2, C**3+4*C, C*D, D**3])
                chart({D: 1}, [A, C+B**3, B**5])
            elif m == Y*Z:
                chart({A: 1}, [16*B+C*D**2, C**3+4*C, (C**2+4)*D, D**3])
                chart({D: 1}, [A, B**3, C])
            else:
                chart({A: 1}, [4*B+D**2, 16*C**3+64*C-D**4, 64*C*D-D**5, D**7])
                chart({D: 1}, [A, B, C])
        print(m, 'orbit rank 15, block algebra and rank-two charts', flush=True)
    f = seven()
    assert tangent(f) == (15, 1)
    assert sp.groebner(f, *VARS).is_zero_dimensional
    minors = rank_two(f)
    for t in (B, C, D):
        same_ideal([p.subs(t, 1) for p in minors], [1], [u for u in COEFFS if u != t])
    print('Seven, a unique square and no rank-two form')


def twists():
    # For order 8 only the mixed term has variable weight.
    for m, weight in zip(MIXED, [1, 3, 5, 6]):
        n = 8
        t = (0, 1, 2, 4)
        degrees = []
        for q in eight(m):
            values = {(t[i]+t[j]) % n for (i, j), c in zip(PAIRS, coefficients(q)) if c}
            degrees.append(values.pop())
            assert not values
        assert degrees == [0, 2, 4, weight]
        character = sum(degrees)-sum(t)
        orders = [n//gcd(n, *(4+4*j*w-j*character for w in t)) for j in range(n)]
        assert orders == {1: [2]*8, 3: [2, 4, 1, 4]*2, 5: [2]*8,
                          6: [2, 8, 4, 8, 1, 8, 4, 8]}[weight]
        print(m, orders)


def socle(forms):
    """Evaluate degree four on the socle via the 34-dimensional relation space."""
    quartics = [sp.prod(VARS[i] for i in a) for a in combinations_with_replacement(range(4), 4)]
    products = [sp.Poly(f*m, *VARS) for f in forms for m in MONOMIALS]
    kernel = sp.Matrix([[f.coeff_monomial(t) for t in quartics] for f in products]).nullspace()
    assert len(kernel) == 1
    row = kernel[0]
    pivot = next(i for i, x in enumerate(row) if x)
    return quartics[pivot], {m: x/row[pivot] for m, x in zip(quartics, row) if x}


def element_orders(forms, record):
    """Direct action on E_4 and orders of the twisted Nakayama maps, factor by factor."""
    from flint import fmpq, fmpq_poly
    from cyclic_five import _matrix_product
    from edge_field import ONE, ZERO

    def poly(entries):
        return fmpq_poly([fmpq(x) for x in entries])

    monomial, trace = socle(forms)
    factors = [VARS.index(x) for x, m in monomial.as_powers_dict().items() for _ in range(m)]
    action = [(a, fmpq(str(trace[sp.prod(VARS[j] for j in a)]))) for a in product(range(4), repeat=4)
              if sp.prod(VARS[j] for j in a) in trace]
    orders = Counter()
    for p, exponent in poly(record['polynomial']).factor()[1]:
        assert exponent == 1
        g = [poly(c) % p for c in record['left']]
        # Remove the common projective factor before taking fourth powers.
        pivot = next(x for x in g if x)
        unit, inv, _ = pivot.xgcd(p)
        assert unit == 1
        g = [x*inv % p for x in g]
        chi = ZERO
        for a, value in action:
            term = ONE*value
            for i, j in zip(factors, a):
                term = (term*g[4*i+j]) % p
            chi += term
        assert chi
        h, d = g, None
        for i in range(1, 9):
            if d is None and all(x == (h[0] if j % 5 == 0 else ZERO) for j, x in enumerate(h)):
                d = i
            if i == 4:
                fourth = h
            if d and i >= 4:
                break
            h = _matrix_product(h, g, p)
        assert d
        # Avoid inverses by comparing H^(4i) with (-chi)^i times the identity.
        h, scalar = fourth, -chi
        for i in range(1, 4*d+1):
            if all(x == (scalar if j % 5 == 0 else ZERO) for j, x in enumerate(h)):
                orders[d, i] += p.degree()
                break
            h = _matrix_product(h, fourth, p)
            scalar = (-scalar*chi) % p
        else:
            raise AssertionError('Nakayama order does not divide four times the projective order')
    return dict(sorted(orders.items()))


def five(value):
    return [Z**2-Y*W, X**2-Z*W, W**2-X*Y, Y**2-value*X*Z]


def five_classes():
    from verify_edge_etale import direct, check_pair
    from verify_cyclic_five_double_point_as import relations as original

    for s in (0, -4, 16, -sp.Rational(16, 9)):
        forms = five(s)
        r = relations(forms)
        assert original(s).col_join(r).rank() == 6
        r = original(s)
        data = direct(r, r).record()
        check_pair(r, r, data)
        counts = element_orders(forms, data)
        if s == 0:
            expected = {(1, 2): 1, (5, 10): 4}
        elif s == -4:
            expected = {(1, 2): 1, (2, 2): 5, (4, 2): 10, (5, 10): 4}
        else:
            expected = Counter({(1, 2): 1, (2, 2): 15, (3, 6): 20, (4, 2): 30, (5, 10): 24})
            expected[2, 2 if s == 16 else 1] += 10
            expected[6, 6 if s == 16 else 3] = 20
        print('s', s, counts, flush=True)
        assert counts == expected


def groups():
    from edge_comparison import Edge
    from verify_edge_etale import check_pair
    for m in (*MIXED, 7):
        f = seven() if m == 7 else eight(m)
        r = relations(f)
        edge = Edge(r)
        assert edge.dimension == 30
        group = edge.projective_maps(edge)
        assert group.count == (21 if m == 7 else 8)
        degrees = check_pair(r, r, group.record())
        if m != 7:
            assert group.left.is_diagonal()
            assert degrees == [1, 1, 2, 4]
        counts = element_orders(f, group.record())
        if m == 7:
            assert counts == {(1, 2): 1, (3, 6): 14, (7, 14): 6}
        else:
            r4 = {X*Y: 2, Y*Z: 1, Y*W: 2, Z*W: 4}[m]
            r8 = {X*Y: 2, Y*Z: 4, Y*W: 2, Z*W: 8}[m]
            assert counts == {(1, 2): 1, (2, 1 if m == Z*W else 2): 1, (4, r4): 2, (8, r8): 4}
        print(m, 'all maps', group.count, degrees, counts, flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--groups', action='store_true', help='check maps with Singular')
    parser.add_argument('--five', action='store_true', help='check the four order-five strata')
    args = parser.parse_args()
    a, b = (0, 1, 2, 3), (0, 1, 2, 4)
    assert [lattice(n) for n in range(5, 9)] == [[a], [a, b], [b], [b]]
    assert [(u, v) for u in (1, 3, 5, 7) for v in range(8)
            if {(u*x+v) % 8 for x in b} == set(b)] == [(1, 0)]
    print('All primitive multisets of four weights, orders 5 through 8')
    points()
    twists()
    if args.groups:
        groups()
    if args.five:
        five_classes()
