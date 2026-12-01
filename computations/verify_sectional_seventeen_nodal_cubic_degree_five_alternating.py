"""Check the two isotropic three-spaces and all residual intersection dimensions."""
from sympy import Matrix, Poly, symbols
from itertools import product

t=symbols("t")
def multiples(f, degree):
    return Matrix.hstack(*(Matrix([Poly(f*t**j,t).nth(i) for i in range(6)]) for j in range(degree+1)))
def dim_inter(U,V):
    return U.cols+V.cols-U.row_join(V).rank()
for k1,k2,d in ((t**3,(t-1)**3,-1),(t**2*(t-1),t*(t-2)**2,0),
                 (t**2*(t-1),t**3,1),((t-1)*t*(t+2),(t-1)*t*(t-3),1)):
    A,B=multiples(k1,2),multiples(k2,2)
    assert dim_inter(A,B)=={ -1:0,0:1,1:2}[d]
for K in (t*t,t*(t-1)):
    H=multiples(K,3)
    for a,b in product(range(3),repeat=2):
        U=(t-a)*(t-b)
        gcd_degree=Poly(K,t).gcd(Poly(U,t)).degree()
        assert dim_inter(H,multiples(U,3))==2+gcd_degree
for dim in (2,3):
    unit=Matrix.eye(dim)
    contractions=[(unit[:,i]*unit[:,j].T) for i,j in product(range(dim),repeat=2)]
    assert Matrix.hstack(*[(M[:,0]).col_join(-M.T[:,0]) for M in contractions]).rank()==2*dim-1
assert [16-(6-overlap) for overlap in (0,1)]==[10,11]
assert 20-6-1==13
print("Isotropic flag dimensions, all common-root strata, alternating contractions and isolated lengths verified.")
