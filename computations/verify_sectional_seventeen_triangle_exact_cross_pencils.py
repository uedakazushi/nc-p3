"""Exact characteristic-zero certificates on two pencils in the proper third chart.
Dependencies: sympy and python-flint. No input files.
"""
from itertools import combinations_with_replacement
from functools import reduce
from math import factorial, gcd, lcm
from random import Random
import sympy as sp
from flint import fmpz_mat, fmpq_poly, fmpq

x,y,T=sp.symbols("x y T")
p=1009
pairs=list(combinations_with_replacement(range(4),2))
P=[(i,j) for i in range(12) for j in range(12-i)]
b1,b2,b3,c,d=(1,1),(2,4),(3,1),(0,0),(4,20)
B,L,m=y-x*x,y-5*x,x-3*y

def system(degree,values,directions=()):
    monomials=[x**i*y**j for i in range(degree+1) for j in range(degree-i+1)]
    rows=[]
    for (a,b),v in [(point,None) for point in values]+list(directions):
        forms=monomials if v is None else [v[0]*q.diff(x)+v[1]*q.diff(y) for q in monomials]
        rows.append([q.subs({x:a,y:b}) for q in forms])
    result=[]
    for col in sp.Matrix(rows).nullspace():
        den=lcm(*(a.q for a in col))
        nums=[int(den*a) for a in col];div=gcd(*nums)
        result.append(sum(n//div*f for n,f in zip(nums,monomials)))
    return result

jets=[(b1,(1,2)),(b2,(1,4)),(b3,(3,1))]
Q=system(2,[b3,d],jets[2:])
K=system(3,[c,d,b1,b2],[(c,(1,0)),(c,(0,1)),*jets[:2]])
C=system(3,[b1,b2,b3],jets)
W=system(3,[b1,b2,b3,c,d],[(c,(1,5))])
def choose(forms):return sum((i*i+3*i+1)*f for i,f in enumerate(forms))
F=[L*B*m,B*choose(Q),m*choose(K),L*choose(C)]
assert list(map(len,[W,Q,K,C]))==[4,3,2,4]

def coefficient_rank(forms,degree):
    mons=[x**i*y**j for i in range(degree+1) for j in range(degree-i+1)]
    return sp.Matrix([[sp.Poly(f,x,y).coeff_monomial(z) for z in mons] for f in forms]).rank()

# In the admissible quotient the Q-pencil is the entire projective line;
# the second choice describes a genuine line in the C-plane.
assert coefficient_rank([L*m,choose(Q),Q[0]+2*Q[1]],2)==3
assert coefficient_rank([B*m,choose(C),C[1]+2*C[2]],3)==3

def independent_rows(rows,order):
    a=[[n%p for n in rows[i]] for i in order]
    permutation=list(order);r=0
    for j in range(len(a[0])):
        i=next((h for h in range(r,len(a)) if a[h][j]),None)
        if i is None:continue
        a[r],a[i]=a[i],a[r];permutation[r],permutation[i]=permutation[i],permutation[r]
        inverse=pow(a[r][j],-1,p);ref=a[r][j:]
        for v in a[r+1:]:
            if v[j]:
                u=v[j]*inverse%p
                v[j:]=[(s-u*t)%p for s,t in zip(v[j:],ref)]
        r+=1
    return permutation[:r]

tpoly=fmpq_poly([0,1])
def interpolate(values):
    dif=list(map(int,values)); coeff=[]
    for j in range(len(values)):
        coeff.append(fmpq(dif[0],factorial(j)))
        dif=[b-a for a,b in zip(dif,dif[1:])]
    result=fmpq_poly([])
    for j in reversed(range(len(coeff))):
        result=result*(tpoly-j)+coeff[j]
    return result

def check(slot,dir_form,normalization):
    evaluate=sp.lambdify((x,y),[*F,dir_form,*W],"math")
    data=[evaluate(a,b) for a,b in P]
    def matrix(t):
        rows=[]
        for vals in data:
            f=vals[:4]; f[slot]+=t*vals[4];g=vals[5:9]
            q=[f[a]*f[b] for a,b in pairs];block=[[0]*100 for _ in range(4)]
            for h,(i,j) in enumerate(pairs):
                block[i][10*h:10*h+10]=[s*g[j] for s in q]
                if i!=j:block[j][10*h:10*h+10]=[s*g[i] for s in q]
            rows+=block
        return rows
    cols=[j for j in range(100) if j!=normalization]
    def without_normalization(A):return [[r[j] for j in cols] for r in A]
    A0=without_normalization(matrix(0))
    rng=Random(1292)
    blocks=[independent_rows(A0,rng.sample(range(312),312)) for _ in range(3)]
    assert all(len(b)==99 for b in blocks)
    # The determinant is of degree at most (50 minus 2) because the omitted
    # column uses two copies of the varying coordinate.
    samples=[[] for _ in blocks]
    for t in range(49):
        A=without_normalization(matrix(t))
        for h,block in enumerate(blocks):
            samples[h].append(fmpz_mat([A[i] for i in block]).det())
    determinants=[interpolate(s) for s in samples]
    assert all(q.degree()==48 for q in determinants)
    assert sum(sum(i==slot for i in pair) for _ in pairs for pair in pairs)==50
    assert sum(i==slot for i in pairs[normalization%10])==2
    rankgcd=reduce(lambda a,b:a.gcd(b),determinants)

    exact=[]
    for t in range(3):
        A=matrix(t);rows=independent_rows(without_normalization(A),list(range(312)))
        H,nullity=fmpz_mat([A[i] for i in rows]).nullspace()
        assert nullity==1
        primitive=[int(H[i,0]) for i in range(100)]
        assert all(sum(u*v for u,v in zip(row,primitive))==0 for row in A)
        exact.append([sp.Rational(h,primitive[normalization]) for h in primitive])
    vector=[sp.Poly(a+(b-a)*T+(u-2*b+a)*T*(T-1)/2,T,domain=sp.QQ) for a,b,u in zip(*exact)]
    weights=[sum(i==slot for i in pair) for _ in pairs for pair in pairs]
    assert all(h.degree()<=2-w for h,w in zip(vector,weights))
    assert vector[normalization]==sp.Poly(1,T,domain=sp.QQ)

    quartics=F.copy();quartics[slot]+=T*dir_form
    checks=[]
    for (a,b),_ in jets:
        # The y direction is transverse on the three flags of this chart.
        z=[sp.Poly(f.diff(y).subs({x:a,y:b}),T,domain=sp.QQ) for f in quartics]
        assert z[0].degree()==0 and z[0].as_expr()!=0
        q=[z[i]*z[j] for i,j in pairs]
        N=[sum((v*w for v,w in zip(vector[10*s:10*s+10],q)),sp.Poly(0,T,domain=sp.QQ)) for s in range(10)]
        checks.append(N[0]*N[4]-N[1]**2)
    mg=reduce(lambda a,b:a.gcd(b),checks)
    assert all(q.degree()==4 for q in checks)
    if slot==3:
        expected=(89*tpoly+1252)*(291*tpoly+4196)**2
        assert mg==(sp.Poly(1479189*T+9375284,T,domain=sp.QQ)).monic()
        Cline=choose(C)+T*(C[1]+2*C[2])
        assert sp.expand(Cline.subs({x:0,y:0})+4*(291*T+4196))==0
        assert sp.expand(Cline.subs({x:sp.Rational(1,3),y:sp.Rational(1,9)})+sp.Rational(1600,243)*(89*T+1252))==0
    else:
        expected=(41*tpoly+805)**3
        assert mg==sp.Poly(12633*T-123359,T,domain=sp.QQ).monic()
        boundary=choose(Q)-sp.Rational(805,41)*(Q[0]+2*Q[1])
        assert sp.rem(boundary,m,x)==0
    assert rankgcd==expected/expected[expected.degree()]
    print('variable quartic coordinate',slot,'rank minors',rankgcd.factor(),'prior gcd',mg.factor_list(),flush=True)
    for root in sp.polys.polytools.ground_roots(mg):
        u=sp.symbols('u:4'); z=[u[i]*u[j] for i,j in pairs]
        v=[f.eval(root) for f in vector]
        N=sp.zeros(4)
        for h,(i,j) in enumerate(pairs):
            N[i,j]=N[j,i]=sum(a*b for a,b in zip(v[10*h:10*h+10],z))
        assert N[0,0]!=0
        assert all(sp.expand(N[0,0]*N[i,j]-N[i,0]*N[0,j])==0 for i in range(4) for j in range(4))
        print('The only remaining identity matrix has generic rank one at',root,flush=True)
    return rankgcd,mg

if __name__=='__main__':
    check(3,L*(C[1]+2*C[2]),99)
    check(1,B*(Q[0]+2*Q[1]),94)
