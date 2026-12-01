#!/usr/bin/env python3
"""Exact K0 checks for the Beilinson P3 filtration certificate.

The actual filtrations and Ext vanishing are proved in
research/notes/beilinson_filtration.tex; this checks numerical identities only.
"""

from sympy import Matrix, eye, ones, zeros

C = Matrix([[1, 4, 10, 20], [0, 1, 4, 10], [0, 0, 1, 4], [0, 0, 0, 1]])
D = Matrix([[1, 3, 3, 1], [0, 1, 2, 1], [0, 0, 1, 1], [0, 0, 0, 1]])
L = zeros(4)
for j in range(3):
    L[j + 1, j] = 1
Q = (eye(4) + L) ** 4
F = -C * C.inv().T
b = Matrix([4, 6, 4, 1])
rho = Matrix([[1, -3, 3, -1]])

assert D.det() == 1
assert F * D == D * Q
assert D * b == C * ones(4, 1) == Matrix([35, 15, 5, 1])
assert sum(D * b) == 56
assert rho * F == rho
assert rho * D == Matrix([[1, 0, 0, 0]])
assert (Q - eye(4)) ** 4 == zeros(4)
assert (Q - eye(4)) ** 3 * b == Matrix([0, 0, 0, 256])
orbit = Matrix.hstack(*(F**m * D * b for m in range(4)))
assert orbit.rank() == 4
print("PASS: K0 orientation, filtration multiplicities, cubic growth, minimum four factors.")
