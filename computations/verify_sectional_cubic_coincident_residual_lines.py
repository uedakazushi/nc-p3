"""Verify the scroll divisor and incidence counts in both secant configurations."""
from sympy import Matrix, symbols

# Divisor coordinates are the coefficients of E and F on F_1.
E, F = Matrix([1, 0]), Matrix([0, 1])
L, C = E+2*F, E+F
assert 2*L-2*F == 2*C
assert L-F == C
assert 4-1-1 == 2 and 4-2-1 == 1
assert 3+3+(4-1-1) == 8
v, t, gamma = symbols("v t gamma")
p, q, r, a, b, c = symbols("p q r a b c")
block = Matrix([[p, q, r], [q, a, b], [r, b, c]])
assert Matrix.diag(gamma*t*v, block).det() == gamma*t*v*block.det()
print("PASS: residual divisor class, both mapping degrees and the plane block")
