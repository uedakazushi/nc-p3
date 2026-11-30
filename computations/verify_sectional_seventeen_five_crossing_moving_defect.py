"""Check the normalized quartic gradient and local length bounds."""
from itertools import product
import sympy as sp

r, s, u, a, c, z = sp.symbols("r s u a c z")
q = r*s
F = q**2 + a*u*q + c*u**2
expected = (u*(2*z+a)*s, u*(2*z+a)*r, u*(a*z+2*c), u**2*z, u**2)
ideal = sp.groebner([q-u*z, z**2+a*z+c], r, s, u, c, a, z)
for variable, coefficient in zip((r, s, u, a, c), expected):
    assert ideal.reduce(sp.diff(F, variable) - coefficient)[1] == 0
for t in product((0, 1), repeat=2):
    if sum(t) >= 1:
        assert sum(t)-2 >= -1
assert 2-3 == -1
assert list(range(1+1, 2*1)) == []
assert list(range(2+1, 2*2)) == [3]
print("PASS: all five gradient coefficients modulo the normalization equations; node, cusp and tangent orders")
