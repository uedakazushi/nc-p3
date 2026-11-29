"""Exact plane-section divisibility and cusp contact checks."""
from sympy import Matrix, Poly, factor, symbols

s, t, w, a, b, c, e, f, j = symbols("s t w a b c e f j")
d0, d1, d2, d3 = symbols("d0:4")
# In the basis given by the two opposite lines, q is the last column.
N = Matrix([
    [a, t*b, s*c, s*t*d0],
    [t*b, t*e, s*t*j, s*t*d1],
    [s*c, s*t*j, s*f, s*t*d2],
    [s*t*d0, s*t*d1, s*t*d2, s*t*d3],
])
det = Poly(N.det(method="domain-ge"), s, t)
assert det and all(i >= 2 and j >= 2 for i, j in det.monoms())
# When d annihilates q, use a basis with d supported on just one row.
isotropic = N.subs({d0: 1, d1: 0, d2: 0, d3: 0})
assert factor(isotropic.det() + s**2*t**2*isotropic[1:3, 1:3].det()) == 0

# Restrict a projected quadric to the normalization of a cuspidal plane
# cubic through q, and remove the length-two base divisor.
z, u, v, coeff = symbols("z u v coeff")
restricted = (z*u + coeff*v**2).subs({z: w**2+w**3, u: w**2, v: w**3})
normalized = Poly(restricted.expand()/w**2, w)
assert normalized.nth(0) == normalized.nth(1) == 0
assert normalized.nth(2) == 1
print("PASS: two doubled input lines, residual symmetric minor, and normalized cusp contact")
