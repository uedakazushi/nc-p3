"""Verify the singular-lift normal form and both ranks of the intertwiner."""
from sympy import Matrix, Poly, expand, symbols, zeros

a, b, c, d = coordinates = symbols("a b c d")
L = Matrix([[a,b],[c,d]])
J = Matrix([[0,1],[-1,0]])
params = symbols("s0 s1 s2 m0 m1 m2")
s0, s1, s2, m0, m1, m2 = params
S = Matrix([[s0,s1],[s1,s2]])
M = Matrix([[m0,m1],[m2,-m0]])
K = S*L + J*L*M
assert expand((L.T*K)[0,1]-(L.T*K)[1,0]) == 0
coefficients = Matrix([Poly(entry,*coordinates).coeff_monomial(x)
                       for entry in K for x in coordinates])
assert coefficients.jacobian(params).rank() == 6
# The alternating map hits all ten quadratics, certifying exhaustiveness.
generic_entries = symbols("k:16")
generic = Matrix(2,2,[sum(generic_entries[4*i+j]*x for j,x in enumerate(coordinates))
                       for i in range(4)])
value = L.T*generic
terms = Poly(value[0,1]-value[1,0],*coordinates).coeffs()
assert Matrix(terms).jacobian(generic_entries).rank() == 10
# Rank-one L intertwines even when the common eigenvalue is zero.
for eigenvalue in (0, 3):
    special = Matrix([[1,0],[0,0]])
    right = Matrix([[eigenvalue,0],[7,-eigenvalue]])
    left = Matrix([[-eigenvalue,5],[0,eigenvalue]])
    assert left*special + special*right == zeros(2)
    assert left.det() == right.det()
print("PASS: six-dimensional normal form, ten alternating coefficients, rank-one boundary")

B = J*L*M*L.adjugate()
assert (B-B.T).applyfunc(expand) == zeros(2)
assert (B*L - L.det()*J*L*M).applyfunc(expand) == zeros(2)
u0, u1, v0, v1 = symbols("u0 u1 v0 v1")
u = Matrix([u0,u1])
v = Matrix([v0,v1])
on_quadric = B.subs(dict(zip(coordinates,list(u*v.T))), simultaneous=True)
factor = (v.T*M*J*v)[0]
assert (on_quadric - factor*(J*u)*(J*u).T).applyfunc(expand) == zeros(2)
assert Matrix(Poly(factor,v0,v1).coeffs()).jacobian([m0,m1,m2]).rank() == 3
print("PASS: the cubic lift reduces on the quadric to the conic point times a binary quadratic")
