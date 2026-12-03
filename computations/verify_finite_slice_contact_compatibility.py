#!/usr/bin/env python3
"""Exact length-three examples for adjacent marked rank-one slices."""

from itertools import combinations, product

import sympy as sp


I = sp.eye(3)


def unit(row, col):
    return I[:, row - 1]*I[col - 1, :]


def pencil(matrices, coordinates):
    return sum((t*a for t, a in zip(coordinates, matrices)), sp.zeros(3))


def minors(matrix):
    pairs = tuple(combinations(range(3), 2))
    return [matrix.extract(rows, cols).det() for rows in pairs for cols in pairs]


def basis(generators, variables):
    return tuple(sp.groebner(generators, *variables, order="lex", domain=sp.QQ))


def flatten(matrix):
    return list(matrix)


def check_edge_finiteness(first, second):
    variables = sp.symbols("a b c d")
    for i, j in product(range(3), repeat=2):
        ell, y = list(variables[:2]), list(variables[2:])
        ell.insert(i, 1)
        y.insert(j, 1)
        ell, y = sp.Matrix([ell]), sp.Matrix(y)
        left, right = ell*pencil(first, y), pencil(second, ell)*y
        constraints = [left[k]-ell[k]*left[i] for k in range(3) if k != i]
        constraints += [right[k]-y[k]*right[j] for k in range(3) if k != j]
        g = sp.groebner(constraints, *variables, order="grevlex", domain=sp.QQ)
        assert g.is_zero_dimensional or list(g) == [1], (i, j)


def check_unequal_lines(F, S, y, rho_f, s, t):
    x, a, b, c, d = sp.symbols("x a b c d")
    D, R, J = sp.diag(1, 0, -1), unit(3, 1), sp.ones(3)
    H = J-I-D-R
    T = I[:, [2, 0, 1]]
    Q = tuple(S*m*S.T for m in (D, H, R))
    P = tuple(T*m*T.T for m in (D, R, H))
    for z, expected in ((x, (1,)), (a, (1,)), (b, (x, a, c)), (c, (x, a**2, b))):
        generators = [item.subs(z, 1) for item in minors(x*I+a*D+b*J+c*R)]
        assert basis(generators, tuple(v for v in (x, a, b, c) if v != z)) == expected

    planar = [s**2, s*t, t**2]
    base = sp.groebner(planar, s, t, domain=sp.QQ)
    ell, w = sp.Matrix([[d, 0, 1]]), sp.Matrix([d, 1, 0])
    assert basis(planar+[d**2, s-d*t, d+t], (d, s, t)) == (d+t, s, t**2)
    assert basis(planar+[d**2, t-d*s, d+s], (d, s, t)) == (d+s, s**2, t)
    for side, family, first, factor, kernel, at_f, other_det in (
        ("incoming", Q, True, ell.T, sp.Matrix([[0, 1, -d]]), y.T, -1),
        ("outgoing", P, False, w, sp.Matrix([[0, -d, 1]]), rho_f, -2),
    ):
        m = sp.Matrix.hstack(*(z*y for z in family), y).col_join(at_f.row_join(sp.zeros(1)))
        assert m.subs({s: 0, t: 0}).rank() == 3
        assert base.reduce(sp.expand(m.det()))[1] == (-s if first else -t)
        isolated = sp.ones(3, 1)
        for v, row, expected in ((factor, kernel, 0), (isolated, isolated.T, other_det)):
            cols = [z.T*v if first else z*v for z in F]
            M = sp.Matrix.hstack(*cols, v).col_join(row.row_join(sp.zeros(1)))
            assert sp.rem(sp.expand(M.det()), d**2, d) == expected
            if expected == 0:
                assert M.subs(d, 0).rank() == 3

        residual = [d**2, *planar]
        X, B = pencil(family, factor), pencil(F, y)+I/3
        constraints = flatten(X*y)+flatten(ell*B if first else B*w)
        target = (d+t, s, t**2) if first else (d+s, s**2, t)
        assert basis(residual+constraints, (d, s, t)) == target

        check_edge_finiteness(F, Q) if first else check_edge_finiteness(tuple(z.T for z in P), F)
        print(f"PASS equal-length {side} contact: all nine edge charts finite, both determinant projections exact.")
    print("PASS two length-two graphs at one F point: distinct ideals (s) and (t) rule out four-edge completion.")


def main():
    x, a, b, c, s, t, p, q = sp.symbols("x a b c s t p q")
    F = (unit(1, 1)-I/3, unit(2, 1)+unit(1, 2)-unit(1, 3), unit(3, 1)+unit(1, 3))
    S = I[:, [1, 0, 2]]
    Q = tuple(S*m*S.T for m in F[::-1])
    P = (unit(1, 3), unit(2, 1), unit(3, 2))

    for space in (F, Q, P):
        assert sp.Matrix.hstack(*(m.reshape(9, 1) for m in (I, *space))).rank() == 4

    source = ((x+a/3)*I+pencil(F, (a, b, c)))*(I+unit(2, 3))
    assert source == sp.Matrix([[x+a, b, c], [b, x, x], [c, 0, x]])
    f_ideal = minors(source)
    # No point lies on a=0: the projective saturation follows from x²,b²,c²
    # in the radical there, checked on all three standard affine charts.
    for coordinate in (x, b, c):
        values = {a: 0, coordinate: 1}
        rest = [v for v in (x, b, c) if v != coordinate]
        assert basis([m.subs(values) for m in f_ideal], rest) == (1,)
    assert basis([m.subs(a, 1) for m in f_ideal], (x, b, c)) == (x, b**2, b*c, c**2)
    p_ideal = minors(x*I+pencil(P, (a, b, c)))
    for v in (a, b, c):
        rest = tuple(i for i in (x, a, b, c) if i != v)
        assert basis([m.subs(v, 1) for m in p_ideal], rest) == rest
    assert basis([m.subs(x, 1) for m in p_ideal], (a, b, c)) == (1,)
    print("PASS single-slice ideals: two planar length-three slices and three reduced points.")

    y = sp.Matrix([1, s, t])
    ell = sp.Matrix([[p, q, 1]])
    u_f, rho_f = y, sp.Matrix([[1, s, t-s]])
    u_q, rho_q = sp.Matrix([q, 1, p]), sp.Matrix([[q, 1, p-q]])
    H, X = pencil(F, y)+I/3, pencil(Q, ell)+I/3
    square = [p**2, p*q, q**2, s**2, s*t, t**2]
    ambient = sp.groebner(square, p, q, s, t, domain=sp.QQ)
    assert all(ambient.reduce(e)[1] == 0 for e in flatten(H-u_f*rho_f)+flatten(X-u_q*rho_q))
    equations = [(rho_q*y)[0], (ell*u_f)[0]]
    expected = (p+t, q+s, s**2, s*t, t**2)
    assert basis(square+equations, (p, q, s, t)) == expected
    assert basis(square+flatten(ell*H)+flatten(X*y), (p, q, s, t)) == expected

    # Incoming determinants at F and Q both vanish in their full local rings.
    incoming_f = sp.Matrix.hstack(*(m*y for m in Q), y).col_join(u_f.T.row_join(sp.zeros(1)))
    incoming_q = sp.Matrix.hstack(*((ell*m).T for m in F), ell.T).col_join(rho_q.row_join(sp.zeros(1)))
    for matrix in (incoming_f, incoming_q):
        assert matrix.subs({p: 0, q: 0, s: 0, t: 0}).rank() == 3
        assert ambient.reduce(matrix.det())[1] == 0
    print("PASS incoming edge: length-three graph, both physical projections invertible on the graph.")

    reduced = [s**2, s*t, t**2]
    for i, m in enumerate(P):
        # At each point w=e_i of the reduced P slice the starred value is zero.
        w = I[:, i]
        ideal = basis(reduced+flatten(H*w)+flatten(m*y), (s, t))
        assert ideal == ((s, t) if i == 2 else (1,))
    outgoing_f = sp.Matrix.hstack(*(m*y for m in P), y).col_join(rho_f.row_join(sp.zeros(1)))
    assert outgoing_f.subs({s: 0, t: 0}).rank() == 3
    # Only one linear condition appears if we retain the P edge without its
    # rank-one slice. This is an additional local transfer obstruction.
    linear = sp.groebner(reduced, s, t, domain=sp.QQ).reduce(outgoing_f.det())[1]
    assert linear != 0
    print("PASS outgoing rank-one incidence: one reduced point, incompatible with the incoming graph.")
    print("PASS outgoing determinant on the unrestricted P edge: a nonzero linear form in the F local ring.")
    check_unequal_lines(F, S, y, rho_f, s, t)


if __name__ == "__main__":
    main()
