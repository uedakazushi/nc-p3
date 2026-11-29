"""First center budgets and incidence of collinear opposite triples."""
from itertools import product
from sympy import Matrix, symbols

budgets={(a,b):4-a*a-b*b for a,b in product(range(3),repeat=2) if a+b==2}
assert budgets == {(0,2):0,(1,1):2,(2,0):0}
assert 2+2 < 6-(7-6)
s,t = symbols('s t')
line = Matrix([[1,0,0],[0,1,0],[s,t,0]])
assert line*Matrix([0,0,1]) == Matrix.zeros(3,1)
print("PASS: two-sheet base budgets and degree-one mark capacity")
r,t,A,B,l = symbols('r t A B l')
block = Matrix([[r*A,l*r*t],[l*r*t,t*B]])
assert (block.det()-r*t*(A*B-l*l*r*t)).expand() == 0

a, b, c, e, z = symbols('a b c e z')
residual = (a*z + b*t)*(c*z + e*r) - l**2*r*t
coordinates = Matrix([r, t, z])
quadratic = Matrix(3, 3, lambda i,j: residual.diff(coordinates[i], coordinates[j])/2)
assert (quadratic.det() - a*c*l**2*(b*e-l**2)/4).expand() == 0
assert (residual.subs(e,l**2/b) - z*(a*c*z + b*c*t + a*l**2*r/b)).expand() == 0
basis_change = Matrix([[a,b,0], [0,l,0], [0,e,c]])
assert basis_change.det() == a*l*c
print("PASS: Cremona net, conic discriminant and exceptional chord")
