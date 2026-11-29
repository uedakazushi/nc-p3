"""Exact tangent determinant and a polynomial certificate of no common direction."""
from sympy import Matrix, expand, factor, resultant, symbols
h,r,t = symbols("h r t")
a,b,c,d,e,f,u,v = symbols("a b c d e f u v")
M = r*Matrix([[a,b],[b,c]])+t*Matrix([[d,e],[e,f]])
column = Matrix([u,v])
S = Matrix([[0,h*u,h*v], [h*u,M[0,0],M[0,1]], [h*v,M[1,0],M[1,1]]])
assert expand(S.det()+h*h*(column.T*M.adjugate()*column)[0]) == 0

# In the basis of the two sheet velocities the first-order equations are
# Mr*V1=-a1*b, Mt*V2=-a2*b and Mr*V2=Mt*V1=-e.
a1,a2,U,V = symbols("a1 a2 U V")
Mr = -Matrix([[a1*U,a1*V],[a1*V,a2*U]])
Mt = -Matrix([[a1*V,a2*U],[a2*U,a2*V]])
delta = a2*U**2-a1*V**2
pencil = r*Mr+t*Mt
linear = (Matrix([[U,V]])*pencil.adjugate()*Matrix([U,V]))[0]
assert expand(pencil.det()-delta*(a1*r*r-a2*t*t)) == 0
assert expand(linear-delta*(-U*r+V*t)) == 0
assert factor(resultant(a1*r*r-a2, -U*r+V,r)+delta) == 0
print("PASS: third tangent plane, distinct rank-drop directions and nonzero resultant")
