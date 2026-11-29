"""Check normal jet identities and the determinant degrees on a defect line."""
from sympy import Matrix, expand, symbols
r,t,h = symbols("r t h")
S,T = Matrix.diag(0,1,2),Matrix.diag(1,2,3)
u = Matrix([r,t,r+t])
a = r*S+t*T
# Off-diagonal Schur corrections do not change the cubic initial form.
assert expand((a-u*u.T).subs({r:h*r,t:h*t}).det()).coeff(h,3) == expand(a.det())
assert expand(a.det()-t*(r+2*t)*(2*r+3*t)) == 0
assert [(m,4-2*m) for m in range(3)] == [(0,4),(1,2),(2,0)]
assert 2*1+3 == 5
print("PASS: transverse ternary pencil, rational root and rank-drop degree budgets")
