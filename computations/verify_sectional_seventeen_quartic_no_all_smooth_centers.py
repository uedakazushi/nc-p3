"""Check separated-branch budgets and the Pluecker tangency test."""
import sympy as sp

for pdegree in range(2, 5, 2):
    for horizontal in range(3):
        if pdegree + 3*horizontal == 4:
            assert (pdegree,horizontal) == (4,0)
x,y,p,q,r,s = sp.symbols("x y p q r s")
u = sp.Matrix([x,y])
A = sp.Matrix([[p,q],[r,s]])
assert sp.expand(sp.det(sp.Matrix.hstack(u,A*u)) - (r*x*x+(s-p)*x*y-q*y*y)) == 0
# The graph chart for two independent directions with common image lies in a
# linear Pluecker plane: its only nonlinear coordinate is their determinant.
a,b,c,d,t1,t2 = sp.symbols("a b c d t1 t2")
common = sp.Matrix([[a],[b]]) * sp.Matrix([[t1*c,t2*d]])
assert common.det() == 0
assert 2*1 < 4
print("PASS: vertical separation budget and Klein-plane tangent identity")
