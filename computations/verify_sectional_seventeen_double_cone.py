"""Branch classes and norm/trace intersection ledgers on a double quadric cone."""
from sympy import Matrix
E,F = Matrix([1,0]),Matrix([0,1])
def dot(x,y,j):
    return x.dot(Matrix([[-j,1],[1,0]])*y)
pairs = {(a,b) for a in range(3) for b in range(3)
         if a+b in (1,2) and (not a or b >= 2*a-1)}
assert pairs == {(0,1),(0,2),(1,1)}
for a,b in pairs:
    g = a+b-1
    assert 8+2*dot((a-2)*E+(b-4)*F,E+3*F,2) == 2*g-2
    if a:
        H,L,K = 2*E+3*F,2*E+2*F,-2*E-3*F
        assert 2*L-K-2*H == 2*E+F
        assert dot(H,E+F,1) == 3 and dot(L,E+F,1) == 2
    else:
        H,L,K = E+6*F,E+4*F,-2*E+(2*g-6)*F
        assert 2*L-K-2*H == 2*E+(2-2*g)*F
        assert dot(2*L-K-2*H,H,4) == 4+2-2*g
print("PASS: double-cover branch classes, adjunction and vertex conductor lengths")
