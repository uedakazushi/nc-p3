"""Verify the conductor factor, cone divisor degrees, and all residual mark budgets."""
import sympy as sp

s, t, z, y = sp.symbols('s t z y')
b0, b1, b2, a0 = sp.symbols('b0 b1 b2 a0', nonzero=True)
a, n = sp.symbols('a n')
coordinates = sp.Matrix([z*s*s, z*s*t, z*t*t])
coefficients = sp.Matrix([b0, b1, b2])
b = b0*s*s + b1*s*t + b2*t*t
h = coordinates.dot(coefficients)/a0
assert sp.expand(b*n + a*h - b*(n + a*z/a0)) == 0
# Intersection form on (negative section, fiber). The residual section after
# removing k vertical components has hyperplane degree 4-k.
form = sp.Matrix([[-2, 1], [1, 0]])
hyperplane = sp.Matrix([1, 2])
for k in range(5):
    degree = (hyperplane.T * form * sp.Matrix([1, 4-k]))[0]
    assert degree == 4-k
    for m in range(k+1):
        for identically_zero in range(m+1):
            horizontal = 2*degree - identically_zero
            if horizontal >= 0:
                vertical = 2*(m-identically_zero) + 3*identically_zero
                assert horizontal + vertical <= 8
for m in range(5):
    assert 2*m <= 8
    for identically_zero in range(min(2, m)+1):
        assert m + 2*identically_zero <= 8
print("PASS: conductor factor, resolved cone intersection form and all residual mark bounds")
