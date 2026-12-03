#!/usr/bin/env python3
"""Exact degree-two kernel equations at a planar point of Hilbert peak three."""

import sympy as sp


def main():
    x, y, a, t = sp.symbols("x y a t")
    coefficients = sp.symbols("c:8")
    matrix = sp.Matrix(2, 2, lambda i, j: coefficients[4*i + 2*j] * x
                       + coefficients[4*i + 2*j + 1] * y)
    row, column = sp.Matrix([[x + y, x - 2*y]]), sp.Matrix([x, y])
    equations = [sp.Poly(entry, x, y).coeff_monomial(term)
                 for entry in [*(row * matrix), *(matrix * column)]
                 for term in (x*x, x*y, y*y)]
    assert sp.linear_eq_to_matrix(equations, coefficients)[0].rank() == 8
    # On a ring with a quadratic initial relation the conclusion can fail.
    linear = sp.diag(y, x)
    assert all(sp.rem(entry, x*y, x, y) == 0 for entry in
               [*(linear * column), *(column.T * linear)])
    # Tangent-plane minors kill each coordinate on geometric points.
    tangent = sp.Matrix([[a, x, y], [x, 0, 0], [y, 0, 0]])
    assert tangent.extract((0, 1), (0, 1)).det() == -x*x
    assert tangent.extract((0, 2), (0, 2)).det() == -y*y
    d11, d12, d21, d22 = sp.symbols("d11 d12 d21 d22")
    block = sp.Matrix([[d11, d12], [d21, d22]])
    assert sp.expand((t * block).det() - t**2 * block.det()) == 0
    print("PASS planar first jets, opposite null vectors and self-slice minors.")


if __name__ == "__main__":
    main()
