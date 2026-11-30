"""Check the local slope ranks, mark budget, and cubic tangent parameterization."""
from sympy import Matrix, symbols
u, v = symbols("u v")
jets = Matrix([[1,1],[u,v]])
assert jets.det() == v-u and jets.subs(v,u).rank() == 1
assert (5+1)*3+1 < 20
# A basepoint-free example with first two coordinates u^3 and u*v^2.
X, Y, Z = u**3, u*v*v, v**3
assert Y**3 == X*Z**2
print("PASS: nodal slope criterion, 19-mark ceiling, and cubic tangent model")
