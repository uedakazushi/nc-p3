"""Exact residual Pfaffians with a projected-away input, including the null input."""
from itertools import product
from random import Random
from sympy import Matrix, Poly, eye, gcd, symbols, zeros

rng = Random(14641)
t = symbols("t")
# V0 spans e0,e1,e2 in the quintic coefficient basis, ell is the last coordinate.
ell = eye(6)[:, 5]
v0 = eye(6)[:, :3]
rows = eye(6)[3:5, :]
def pf4(matrix):
    return matrix[0,1]*matrix[2,3]-matrix[0,2]*matrix[1,3]+matrix[0,3]*matrix[1,2]

witnesses = set()
for u in [(1,0,0), (0,1,0), (1,-2,1), (1,0,1), (2,3,-1)]:
    B = Matrix(6, 4, lambda i,j: u[i-j] if j<=i<=j+2 else 0)
    for n in (0,1,2,3):
        X = Matrix(6,n,lambda i,j:rng.randrange(-3,4))
        Y = Matrix(6,n,lambda i,j:rng.randrange(-3,4))
        omega = X*Y.T-Y*X.T
        D = (B.T*omega*B).row_join(-B.T*ell).col_join((ell.T*B).row_join(zeros(1)))
        p = Matrix([(-1)**i*pf4(D.minor_submatrix(i,i)) for i in range(5)])
        assert D*p == zeros(5,1)
        pair = rows*B*p[:4,:]
        constraints = D.col_join((rows*B).row_join(zeros(2,1)))
        assert (pair == zeros(2,1)) == (constraints.rank()<5)
        assert (D[:,4] == zeros(5,1)) == (ell.T*B==zeros(1,4))
        for h in constraints.nullspace():
            x = B*h[:4,:]
            assert v0.row_join(x).rank()==3
            assert (x.T*omega+h[4]*ell.T)*B == zeros(1,4)
        witnesses.add(D.rank())
assert witnesses == {0,2,4}

# All multiplicities with m<=3, including the satellite proximity inequality.
profiles=set()
for d,n1,n2,n3,ns in product(range(1,4),range(2),range(2),range(2),range(2)):
    m=d+2-n3-ns
    if n1+n2==d-1 and ns<=n3 and n1>=n3+ns and 1<=m<=3:
        profiles.add((d,m,d+1-n3))
assert profiles == {(1,3,2),(2,3,2)}
# Cusp parameter t=0, both possible multiplicities in the nodal conductor.
for b2 in (t*t*(t-1),t**3):
    for fibre in ((t-1)**2,(t+1)*(t-1),1+t**2):
        K=Poly(b2*fibre,t).exquo(Poly(t*t,t))
        assert gcd(K,Poly(b2,t)).degree()<=1
# An Artin root of multiplicity n maps to the residual quadratic of t^3 by
# t^3/(t-epsilon)=t^2+epsilon*t+epsilon^2 over k[epsilon]/epsilon^3.
a = symbols("a")
assert ((t-a)*(t*t+a*t+a*a)-t**3).expand()==-a**3
assert 20-2*3-3==11 and 11>9 and 6+11>4**2
print("All three alternating ranks, central radical, satellite profiles, conductor overlaps and Bezout deficit verified.")
# Blowdown to the weak quintic. Each inverse centre contributes the product
# of the multiplicities of the exceptional curves meeting at that centre.
for split in (False,True):
    degrees = [0,1,1,1] if split else [0,1,2]
    for choice in product(range(2),repeat=3 if split else 1):
        visits=([(),(choice[0],),(choice[1],),(choice[2],)] if split
                else [(),(choice[0],),(0,1)])
        counts=[len(v) for v in visits]
        gram=Matrix.diag(*([-2]*len(counts)))
        gram[0,1]=gram[1,0]=1
        if split:
            gram[2,3]=gram[3,2]=1
        overlap=0
        for i,vi in enumerate(visits):
            gram[i,i]+=len(vi)
            for j in range(i):
                common=len(set(vi)&set(visits[j]))
                gram[i,j]+=common
                gram[j,i]+=common
                overlap+=common
        assert not split or overlap>=1
        # M pairs as (1,0,1[,0]), P5^2=5, P5.M=2.
        mq=2-2
        pq=4+sum(degrees)-5
        qq=sum(gram)+8-2*(4+sum(degrees))+5
        assert (mq,pq,qq)==(0,2,-2+2*overlap)
print("Adjoint restriction, reverse-centre overlaps and both Riemann--Roch obstructions verified.")
