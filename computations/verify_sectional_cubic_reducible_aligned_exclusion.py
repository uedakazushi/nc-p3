"""Intersection and blow-up identities for the aligned reducible conductor."""
from sympy import Matrix, diag, symbols, expand

# Negative section, ruling, four total exceptional classes.
form = diag(1, 1, -1, -1, -1, -1)
form[:2, :2] = Matrix([[-1, 1], [1, 0]])
E, F, e, f, z, w = [Matrix.eye(6)[:, i] for i in range(6)]
L = E + 2*F
D = 2*L-e-f-z-w
Kneg = 2*E+3*F-e-f-z-w
h = L-e-f
def dot(a, b):
    return (a.T*form*b)[0]
assert D-F == Kneg and dot(Kneg, Kneg) == 4
assert [dot(h, c) for c in (E-e, F-f, F-e, e, f)] == [0, 0, 0, 1, 1]
assert dot(h, 2*L-e-f) == 4
assert 2*L-3*F-E == E+F and dot(2*L, E+F) == 4
assert 13 + dot(Kneg, Kneg) > 16
# After two successive blow-ups of a simple curvilinear double point,
# the chart (x,y)=(u,v*u^2) has fixed base factor u^2.
u,v = symbols("u v")
for j in range(4):
    monomial = u**(3-j)*(v*u**2)**j
    assert expand(monomial/u**2).subs(u, 0) == 0
print("PASS: anticanonical residual degree, nodal projection, and aligned double-center valuations")
