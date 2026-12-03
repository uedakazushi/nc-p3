#!/usr/bin/env python3
"""Exact four-finite input and quadratic-dual plane-colon certificate over Q."""

from itertools import combinations, combinations_with_replacement, product

import sympy as sp


def monomial(exponents, variables):
    return sp.prod(x**n for x, n in zip(variables, exponents))


def component_basis(variables, degree, leading):
    indices = combinations_with_replacement(range(len(variables)), degree)
    exponents = (tuple(word.count(i) for i in range(len(variables))) for word in indices)
    return [monomial(e, variables) for e in exponents
            if not any(all(i <= j for i, j in zip(f, e)) for f in leading)]


def check_point_correspondence(unit, parameters):
    a = sp.symbols("a:4")
    forms = [unit[:, i]*parameters[:, i].T+parameters[:, i]*unit[:, i].T for i in range(4)]
    matrix = sum((c*A for c, A in zip(a, forms)), sp.zeros(4))
    triples = tuple(combinations(range(4), 3))
    minors = [matrix.extract(I, J).det() for I, J in combinations_with_replacement(triples, 2)]
    for x in a:
        variables = tuple(v for v in a if v != x)
        G = sp.groebner([f.subs(x, 1) for f in minors], *variables, order="grevlex", domain=sp.QQ)
        assert G.is_zero_dimensional
    print("PASS rank-two quadric locus finite on all four projective charts, hence actual point edges finite.")


def check_six_direction_model():
    u, v, w = sp.symbols("u v w")
    lines = (u, v, w, u+v+w)
    M = sp.Matrix([[lines[0], -lines[1], 0, 0],
                   [0, lines[1], -lines[2], 0],
                   [0, 0, lines[2], -lines[3]]])
    # Hilbert--Burch calibration: a reduced star configuration of six points.
    for j in range(4):
        determinant = M[:, [i for i in range(4) if i != j]].det()
        expected = sp.prod(lines[i] for i in range(4) if i != j)
        assert sp.expand(determinant**2-expected**2) == 0
    rows = sp.Matrix(lines).jacobian([u, v, w])
    for i, j, k in combinations(range(4), 3):
        assert rows[[i, j, k], :].det()
    for i, j in combinations(range(4), 2):
        point = rows[[i, j], :].nullspace()[0]
        assert M.subs(dict(zip((u, v, w), point))).rank() == 2
    print("PASS Hilbert--Burch direction control: six reduced rank-two points of a 3x4 linear matrix.")


def main():
    x = sp.symbols("x1:5")
    X, I = sp.Matrix([x]), sp.eye(4)
    B = sp.Matrix([[1, 1, 1, 1], [1, 2, 3, 5], [1, 4, 9, 11], [1, 8, 27, 42]])
    for which in product((I, B), repeat=4):
        assert sp.Matrix.hstack(*(choice[:, j] for j, choice in enumerate(which))).det() != 0
    m = list(X*B)
    G = sp.groebner([a*b for a, b in zip(x, m)], *x, order="grevlex", domain=sp.QQ)
    leading = [f.LM(order=G.order).exponents for f in G.polys]
    bases = [component_basis(x, d, leading) for d in range(6)]
    assert list(map(len, bases)) == [1, 4, 6, 4, 1, 0]

    def values(f, d):
        nf = sp.Poly(G.reduce(sp.expand(f))[1], *x)
        return sp.Matrix([nf.coeff_monomial(b) for b in bases[d]])

    def mult(f, d):
        return sp.Matrix.hstack(*(values(f*b, d+1) for b in bases[d]))

    for i in range(5):
        assert sp.Matrix([[values(f*g, 4)[0] for g in bases[4-i]] for f in bases[i]]).det()
    print("PASS all 16 transversal determinants, Hilbert vector 1,4,6,4,1 and all Frobenius pairings.")
    check_point_correspondence(I, B)
    p, q = x[0], m[0]
    assert values(p*q, 2) == sp.zeros(6, 1)
    for f in (p, q):
        assert [mult(f, d).rank() for d in range(4)] == [1, 3, 3, 1]
    print("PASS alternating graph points form exact right zero divisors in every dual degree.")

    generators = [I[:, 1], B[:, 1]]
    A = mult(p, 1)
    quotient = sp.Matrix.hstack(*A.T.nullspace()).T
    direction_basis = sp.Matrix([[int(v == b) for v in x] for b in bases[1]])
    for u, v in (generators, generators[::-1]):
        fu = (X*u)[0]
        plane = sp.Matrix.hstack(I[:, 0], u)
        other = sp.Matrix.hstack(I[:, 0], v)
        ranks = [sp.Matrix.hstack(mult(p, d), mult(fu, d)).rank() for d in range(4)]
        assert ranks == [2, 5, 4, 1]
        K = quotient*mult(fu, 1)*direction_basis
        assert K.rank() == 2 and K*other == sp.zeros(3, 2)
        relation = sp.Matrix.hstack(A, mult(fu, 1)).T.nullspace()[0]
        r = sp.Matrix([[relation.dot(values(f*g, 2)) for g in x] for f in x])
        assert r.rank() == 2 and r*plane == sp.zeros(4, 2) and r == r.T
        # An arbitrary lift to a hyperplane gives a functional row annihilating
        # the required target plane; its failure to be nonzero is precisely U.
        h = sp.Matrix(sp.symbols("h:4"))
        assert (h.T*r*plane) == sp.zeros(1, 2)
    print("PASS two-plane cycle, complete dual ideal profiles, and both kernel conditions for every hyperplane lift.")
    # Check the incidence/Ext counting identity on all eight known rational
    # graph points, including a genuine exceptional gain on each colon move.
    marks = [(I[:, j], B[:, j]) for j in range(4)]+[(B[:, j], I[:, j]) for j in range(4)]
    for g1, g2 in (generators, generators[::-1]):
        source = sp.Matrix.hstack(I[:, 0], g1)
        target = sp.Matrix.hstack(I[:, 0], g2)
        gained = 0
        for index, (here, after) in enumerate(marks):
            rank = sp.Matrix([[values(q*(X*after)[0]*f*g, 4)[0]
                               for g in x] for f in x]).rank()
            on_source = source.row_join(here).rank() == 2
            on_target = target.row_join(after).rank() == 2
            if index == 0:
                assert rank == 3 and on_source and not on_target
            else:
                assert not on_source or on_target
                if on_target and not on_source:
                    assert rank <= 1
                    gained += 1
                if rank == 2:
                    assert on_source == on_target
        assert gained >= 1
    print("PASS mark loss and exceptional Ext gain on all eight rational marks for both directed moves.")
    check_six_direction_model()


if __name__ == "__main__":
    main()
