"""Check the quartic syzygy, its singular-pencil loss and both ruled surface models."""
from sympy import Matrix, Poly, symbols, diag

u,v = symbols("u v")
def syzygy(forms):
    basis = [u**(5-i)*v**i for i in range(6)]
    cols = [Poly(f*l,u,v) for f in forms for l in (u,v)]
    return Matrix([[col.coeff_monomial(m) for col in cols] for m in basis])
assert abs(syzygy([u**4,v**4,u**2*v**2]).det()) == 1
assert syzygy([u**4,u**3*v,u**2*v**2]).rank() == 4
assert 2*(2+2+1)-2*2 == 6 < 20-3-3-6
for j in (0,2):
    E,F,a,b = [Matrix.eye(4)[:,i] for i in range(4)]
    form = diag(1,1,-1,-1)
    form[:2,:2] = Matrix([[-j,1],[1,0]])
    def dot(x,y):
        return x.dot(form*y)
    L = E+(1+j//2)*F
    H0 = 2*L+2*F
    D = L+F-a-b
    H = 2*D
    canonical = -2*L+a+b
    assert (dot(H0,H0),dot(H0,L),dot(H0,F)) == (16,6,2)
    assert dot(D,D) == 2 and dot(H,H+canonical) == 0
    assert H+canonical == 2*F-a-b and D-(H+canonical) == L-F
print("PASS: binary quartic syzygy determinant, corank-two loss and both adjunction ledgers")
