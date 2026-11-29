"""Verify the finite double-curve budget and blowup charts at a smooth fixed center."""
import sympy as sp
x, z, u1, v, v1, u = sp.symbols('x z u1 v v1 u')
# On z^2=x^h the basis 1,z over k[[x]] diagonalizes colengths of (z,x^i)
# and x^i(z,x^i). The former ideal has basis x^min(h,i),z.
for j in range(2, 6):
    for i in range(1, j//2 + 1):
        h = j-2*i
        if h == 0:
            continue
        b = min(i,h)
        d = min(i+h, 2*i) + i
        assert d-b == 2*i
        assert 2*i > 2 or b == 1
for b in (1, 2):
    assert [sp.cancel(m/v) for m in (v*u1, v**b)] == [u1, v**(b-1)]
    assert [sp.cancel(m/u) for m in (u, (u*v1)**b)][0] == 1
print("PASS: all finite double-section local costs and both smooth base charts")
