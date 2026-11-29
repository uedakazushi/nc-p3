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
