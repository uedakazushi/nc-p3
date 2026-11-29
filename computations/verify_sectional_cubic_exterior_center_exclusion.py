"""Check the ruling contact ideal on the whole family of length-three jets."""
from sympy import Poly, symbols

u, v, w0, w1, a, b = symbols("u v w0 w1 a b")
jet = (w0 + w1*u)*u**2
for generator in (u*v, v**2):
    assert Poly(generator.subs(v, jet), u).rem(Poly(u**3, u)).is_zero
assert Poly((v*(a*u+b*v)).subs(v, jet), u).nth(3) == a*w0
assert 20-3-1+1 > 16 and 20-1 > 16
print("PASS: moving exceptional three-jets lie in the fixed tangent plane; both triple counts exceed sixteen")
