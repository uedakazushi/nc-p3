"""Verify the residual ruling, scroll budgets, and the moving double-root obstruction."""
from sympy import expand, factor, symbols

s, t, lam, z0, z1, b2, b4 = symbols("s t lam z0 z1 b2 b4")
w = lam*s*z1 - lam*t*z0
quartic = w*lam**2*b2 + lam**4*b4
assert expand(quartic - lam**3*(b2*(s*z1-t*z0)+lam*b4)) == 0
profiles = []
for h in range(8):  # 0 <= h <= LH0 = 7, also follows directly from the square
    square = 14*h - 4*h*h
    if square >= 8:
        profiles.append((h, square-8, 7-3*h))
assert profiles == [(1, 2, 4), (2, 4, 1)]
assert 1 + (12 + (-2*7 + 2*2))//2 == 2
a,b,c,d,k = symbols("a b c d k")
disc = (2*a*b+2*k*c*d)**2 - 4*(a*a+k*c*c)*(b*b+k*d*d)
assert factor(disc) == -4*k*(a*d-b*c)**2
print("PASS: triple-line ruling, section degrees, base-point and genus budgets, binary discriminant")
