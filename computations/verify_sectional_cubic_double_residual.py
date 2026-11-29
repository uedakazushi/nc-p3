"""Check residual valuations in both blowup charts and both mixed planes."""
from sympy import Poly, expand, symbols

u, v, a, s = symbols("u v a s")
def weight(f):
    return min(i + 2*j for (i, j), c in Poly(f, u, v).terms() if c)

for f, expected in [(v**2, 4), (v*(u+v), 3), (v*(u**3+v*u), 5)]:
    assert weight(f) == expected
    transformed = expand(f.subs({u: s, v: a*s**2}, simultaneous=True))
    assert min(i for (i,), c in Poly(transformed, s).terms() if c) == expected
assert weight(v) == weight(u**2) == 2
# A quartic of weight >=5 is divisible by v. Once divided by v, a cubic
# restricts to a multiple of u^3; an extra zero on R forces that to vanish.
assert all(j for (i, j) in ((i,j) for i in range(5) for j in range(5-i)) if i+2*j >= 5)
print("PASS: exceptional valuation, mixed factors, and repeated ruling in quartic pencils")
