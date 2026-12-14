"""Centralizers of six quadratic Jacobian brackets and the two corrected graphs.

All vector fields act on the column (x,y,z,w). Work over Q in sl(4), and
record the rank of a generator in each one-dimensional algebra. The linear
equations, basis span checks and commutator tests commute with extension.
"""
from itertools import combinations

import sympy as sp

X = x, y, z, w = sp.symbols("x y z w")
PAIRS = tuple(combinations(range(4), 2))
OUTPUTS = tuple(X[i]*X[j] for i in range(4) for j in range(i, 4))


def jacobian(f, g):
    return sp.Matrix([sp.Matrix.vstack(sp.eye(4).row(i), sp.eye(4).row(j),
                                      sp.Matrix([f, g]).jacobian(X)).det()
                      for i, j in PAIRS])


def graph_rank(values, weights):
    rows = []
    for (i, j), value in zip(PAIRS, values, strict=True):
        polynomial = sp.Poly(value, X)
        for powers, coeff in polynomial.terms():
            if coeff:
                assert sum(a*b for a, b in zip(powers, weights)) > weights[i]+weights[j]
        rows.append([polynomial.coeff_monomial(u) for u in OUTPUTS])
    return sp.Matrix(rows).rank()


def stabilizer(values):
    a = sp.Matrix(4, 4, sp.symbols("a:16"))
    bracket = sp.zeros(4)
    for (i, j), value in zip(PAIRS, values, strict=True):
        bracket[i, j], bracket[j, i] = value, -value
    field = a * sp.Matrix(X)
    deriv = bracket.applyfunc(lambda f: sum(f.diff(X[i])*field[i] for i in range(4)))
    equations = deriv - a*bracket - bracket*a.T
    coefficients = [c for f in equations for c in sp.Poly(f, *X).coeffs()] + [a.trace()]
    matrix, rhs = sp.linear_eq_to_matrix(coefficients, list(a))
    assert rhs.is_zero_matrix
    basis = [u.reshape(4, 4) for u in matrix.nullspace()]
    abelian = all(a*b == b*a for a, b in combinations(basis, 2))
    return len(basis), abelian, basis[0].rank() if len(basis) == 1 else None


def verify():
    arith = (3, 2, 1, 0)
    f4, g4 = 2*x*w + 2*y*z, 2*x*z + y*y
    for name, value, weights, expected in [
        ("C4", jacobian(x*y, x*z+y*w), arith, (4, 3, True, None)),
        ("Bs", jacobian(x*y, -y*w+z*z/2), arith, (5, 3, False, None)),
        ("B4", jacobian(x*y, -y*w+z*z/2-x*x/2), arith, (5, 2, True, None)),
        ("B31", jacobian(x*y-x*x/2, -y*w+z*z/2), arith, (5, 1, True, 2)),
        ("A4", jacobian(f4, g4), arith, (6, 1, True, 3)),
        ("A31", jacobian(g4, 2*x*y+w*w), (4, 2, 0, 3), (6, 0, True, None)),
        ("A4-graph", jacobian(f4, g4)-sp.Matrix([0]*5+[64*x*x]),
         arith, (6, 1, True, 3)),
        ("A31-graph", sp.Matrix([x*x, x*y, y*z, x*z, x*w+z*z, y*w-x*y/16]),
         (5, 4, 3, 0), (6, 0, True, None)),
    ]:
        result = (graph_rank(value, weights), *stabilizer(value))
        assert result == expected, (name, result)
        print(name, result)


if __name__ == "__main__":
    verify()
