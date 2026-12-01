#!/usr/bin/env python3
"""Exact identities for sectional_seventeen_kernel_block_lift.tex.

2026-12-01 / v1.  Requires Python 3 and SymPy (checked with 1.14.0).
Run from any directory: python scripts/check_kernel_block_lift.py

The universal polynomial checks below verify formulas and their signs.  The
proof that the displayed columns generate *all* syzygies, the row-relation
dimension theorem, and the saturation statements are in the TeX section.
No finite-field sampling or floating-point computation is used.
"""

from itertools import combinations

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.rings import ring


def determinant_three(matrix):
    """Determinant over an arbitrary commutative coefficient ring."""
    a, b, c = matrix[0]
    d, e, f = matrix[1]
    g, h, i = matrix[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def multiply(left, right, zero):
    return [
        [sum((left[i][k] * right[k][j] for k in range(len(right))), zero)
         for j in range(len(right[0]))]
        for i in range(len(left))
    ]


def minor(matrix, rows, columns):
    return [[matrix[i][j] for j in columns] for i in rows]


def check_chart_factorization():
    values = ring("x,y,z,rho1,rho2,a,b,c,d", QQ)
    domain, x, y, z, rho1, rho2, a, b, c, d = values
    q = [x**2, x*y, (x+y)*z]
    r = [rho1*rho2*x + c*y - (rho1+rho2)*z,
         d*y + (a-b)*z, z+b*y]
    k0 = (x*(z-rho1*x)*(z-rho2*x) + y*z**2
          + a*x*y*z + b*y**2*z + c*x**2*y + d*x*y**2)
    assert k0 == sum((q[i]*r[i] for i in range(3)), domain.zero)
    # This restriction also certifies y does not divide k0 for any parameters.
    assert (k0 - x*(z-rho1*x)*(z-rho2*x)).evaluate(y, 0) == 0
    print("PASS: distinct-chart k0 = q^t r, identically in all parameters")


def check_universal_block():
    values = ring("x,y,z,r1,r2,r3,b00,b01,b02,b11,b12,b22", QQ)
    domain, x, y, z, r1, r2, r3, b00, b01, b02, b11, b12, b22 = values
    zero = domain.zero
    q = [x**2, x*y, (x+y)*z]
    k = [q[0]*r1 + q[1]*r2 + q[2]*r3] + [y*entry for entry in q]
    h = [[y, zero, zero], [-r1, -y, -z],
         [-r2, x, -z], [-r3, zero, x]]
    for column in range(3):
        assert sum((k[i]*h[i][column] for i in range(4)), zero) == zero
    for i in range(4):
        signed_minor = (-1)**i * determinant_three(
            minor(h, [j for j in range(4) if j != i], range(3)))
        assert signed_minor == -k[i]
    print("PASS: H^t k = 0 and all four signed maximal minors equal -k_i")

    block = [[b00, b01, b02], [b01, b11, b12], [b02, b12, b22]]
    matrix = multiply(multiply(h, block, zero), transpose(h), zero)
    assert matrix == transpose(matrix)
    assert multiply(matrix, [[entry] for entry in k], zero) == [[zero]]*4
    determinant_block = determinant_three(block)
    for i in range(4):
        for j in range(4):
            # The (i,j) adjugate entry deletes row j and column i.
            cofactor = (-1)**(i+j) * determinant_three(minor(
                matrix,
                [row for row in range(4) if row != j],
                [column for column in range(4) if column != i],
            ))
            assert cofactor == determinant_block*k[i]*k[j]
    print("PASS: adj(H B H^t) = det(B) k k^t as a universal polynomial identity")
    # The b_ij are independent indeterminates.  Substitution by arbitrary
    # sextics, including all coefficient specializations, preserves identity.


def check_full_coefficient_symmetrizers():
    variables = sp.symbols("c0:16")
    matrix = sp.Matrix(4, 4, variables)
    symmetric_basis = []
    for i in range(4):
        basis_matrix = sp.zeros(4)
        basis_matrix[i, i] = 1
        symmetric_basis.append(basis_matrix)
    for i, j in combinations(range(4), 2):
        basis_matrix = sp.zeros(4)
        basis_matrix[i, j] = basis_matrix[j, i] = 1
        symmetric_basis.append(basis_matrix)
    equations = [entry for basis_matrix in symmetric_basis
                 for entry in matrix*basis_matrix-basis_matrix*matrix.T]
    coefficient_matrix, right_side = sp.linear_eq_to_matrix(equations, variables)
    assert right_side == sp.zeros(len(equations), 1)
    assert coefficient_matrix.rank() == 15
    solutions = coefficient_matrix.nullspace()
    identity = sp.Matrix([int(i == j) for i in range(4) for j in range(4)])
    assert len(solutions) == 1 and solutions[0] == identity
    print("PASS: C T = T C^t for all symmetric T has exactly the scalar solutions")


if __name__ == "__main__":
    check_chart_factorization()
    check_universal_block()
    check_full_coefficient_symmetrizers()
