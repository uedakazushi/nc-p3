"""Verify the compression identities behind the residual plane net."""
from sympy import Matrix, expand, symbols

a,b,c,e,f,h,g = symbols('a b c e f h g')
# Last two coordinates give the complementary direction and p.
n = Matrix([[a,b,c,0],[b,e,f,0],[c,f,h,g],[0,0,g,0]])
assert expand(n.det() + g**2*(a*e-b**2)) == 0
s,t = symbols('s t')
rank_one = Matrix([[s*s,s*t],[s*t,t*t]])
assert rank_one*Matrix([-t,s]) == Matrix([0,0])
print("PASS: plane determinant compression and the rank-one direction map")
k,c0 = symbols('k c0')
chord_matrix = Matrix([[c0*k**2,k*b],[k*b,a]])
assert expand(chord_matrix.det()-k**2*(c0*a-b**2)) == 0
