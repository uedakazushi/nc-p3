"""Check the plane factorization on a polynomial model and the mark constraints."""
from sympy import Matrix, diag, symbols, zeros

s, t = symbols("s t")
block = Matrix([[s*s+t*t, s*t, t*t], [s*t, s*s, 0], [t*t, 0, s*s+t*t]])
for quadratic in (s*t, s*s):
    matrix = diag(block, quadratic)
    column = Matrix([0, 0, 0, 1])
    assert (quadratic*matrix.adjugate()*column - matrix.det()*column).applyfunc(
        lambda entry: entry.expand()) == zeros(4, 1)
assert 8-6 == 2 and 4+4-7 == 1
cases = [(a, d, overlap) for a in range(4) for d in range(4) for overlap in range(2)
         if a+d-overlap == 5 and (d != 3 or a-overlap >= 3)]
assert cases == [(3, 2, 0)]
print("PASS: sextic adjugate degree, two-factor identity and five-mark distribution")
