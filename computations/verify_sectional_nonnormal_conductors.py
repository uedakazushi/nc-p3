"""Verify the conductor lengths and the quartic cone intersection calculations."""

from sympy import Matrix, diag, symbols


def intersection(e, a, b):
    return a.dot(Matrix([[-e, 1], [1, 0]])*b)


E, F = Matrix([1, 0]), Matrix([0, 1])
for m, expected in [(1, (0, 5)), (2, (2, 4)), (3, (1, 3))]:
    A = m*E+(6-m)*F
    K = -2*E-3*F
    genus = 1 + intersection(1, A, K+A)//2
    degree = intersection(1, A, E+F)
    assert (genus, degree) == expected
    assert (2*(3-genus) <= degree) == (m == 2)
for e in (1, 3):
    L = E+(3+e)//2*F
    A = 2*L
    assert -2*E-(2+e)*F + A == F
    assert intersection(e, A, A)-8 == 4

g = symbols("g")
L, H, K = E+4*F, E+6*F, -2*E+(2*g-6)*F
trace = 2*L-K-2*H
assert trace == 2*E+(2-2*g)*F
assert intersection(4, trace-E, E) == -2-2*g
assert intersection(4, trace, F) == 2
print("PASS: cubic scroll conductor fibers, residual base length and quartic cone trace orders")
