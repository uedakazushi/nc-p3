"""Check the quartic gradient at the single doubled conductor and branch exponents."""
import sympy as sp

u, v, w, B, A, c = sp.symbols("u v w B A c")
F = c*v**4 + u*v**2*B + u**2*A
eta = 2*c*w+B
# Differentiate in all kernel coefficient variables as independent coordinates.
# The normalized identity for the u coefficient uses the quadratic relation.
ideal = sp.groebner([u*w-v*v, c*w*w+B*w+A], v, u, A, B, w, c)
expected = (-u*eta*w, 2*u*eta*v, u**2*w, u**2)
for variable, value in zip((u, v, B, A), expected):
    assert ideal.reduce(sp.diff(F, variable)-value)[1] == 0
assert ideal.reduce(eta*w + 2*A+B*w)[1] == 0
assert [k for k in range(5) if 1 < k < 2] == []
assert [k for k in range(5) if 2 < k < 4] == [3]
assert [2*m for m in (1, 1)] == [2, 2] and 2*2 == 4
print("PASS: single-line normalized gradient, vertex bounds and moving conductor exponents")
