#!/usr/bin/env python3
"""Exact K0 checks for the Beilinson P3 filtration certificate.

The actual filtrations and Ext vanishing are proved in
research/notes/beilinson_filtration.tex and normal_flag_filtration.tex;
this checks numerical identities only, including the periodic-module obstruction.
"""

from sympy import Matrix, Rational, expand, eye, ones, symbols, zeros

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

# A symbolic recurrence checks every nonnegative iterate, not only samples.
m = symbols("m", integer=True, nonnegative=True)
c0, c1, c2, c3 = symbols("c0 c1 c2 c3")
t = 4 * m
iterate = eye(4) + t * L + t * (t - 1) / 2 * L**2 + t * (t - 1) * (t - 2) / 6 * L**3
assert iterate.subs(m, 0) == eye(4)
assert (iterate.subs(m, m + 1) - Q * iterate).applyfunc(expand) == zeros(4)
delta = ones(4, 1)
assert F * delta == delta
assert D.inv() * delta == Matrix([0, 0, 0, 1])
last = (D * iterate * Matrix([c0, c1, c2, c3]))[3]
assert expand(last - c3 - t*c2 - t*(t-1)/2*c1 - t*(t-1)*(t-2)/6*c0) == 0
growth = (D * iterate * b).applyfunc(expand)
assert growth.applyfunc(lambda p: p.coeff(m, 3)) == Rational(128, 3) * delta
print("PASS: K0 orientation, filtration multiplicities, cubic growth, minimum four factors.")
print("PASS: all-iterate polynomial, fixed delta, and (128/3) delta leading term.")
