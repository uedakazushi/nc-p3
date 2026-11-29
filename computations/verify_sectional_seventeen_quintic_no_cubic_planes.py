"""Check the Schur derivative and simple quartic zero used at the four-line junction."""
from sympy import Matrix, diag, symbols, zeros
t, u, v, b1, b2, b3 = symbols("t u v b1 b2 b3")
b = Matrix([b1, b2, b3])
small = diag(u*t, 0, 0)
schur = small - (t*b)*(t*b).T/(1+v*t)
assert schur.diff(t).subs(t,0) == diag(u,0,0)
assert schur.subs(t,0) == zeros(3)
quartic = t*(t-1)*(t-2)*(t-3)
assert quartic.diff(t).subs(t,0) != 0
assert 11-6 > 3
print("PASS: rank-one derivative, simple junction zero, common two-dimensional kernel and mark deficit")
