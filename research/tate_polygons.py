"""Tate s-torsion cusp (nc-p3 v1.6). Run with Python 3 and SymPy."""
assert __debug__, "Run without -O for exact checks."
from itertools import permutations, product
import sympy as S

d, m, n, b, c = S.symbols('d m n b c')
N = d**3*b**2 + d*m*b*c - c**2

def mat(*terms):
    result = S.zeros(4)
    for i,j,k in terms:
        result[i,j] = k
    return result

A = mat((0,2,1),(1,1,-1),(3,3,-1))
B = mat((2,0,1),(1,1,-1),(3,3,-d**2))
C, E = mat((1,3,1)), mat((3,1,1))
P = mat((0,1,1),(1,0,-1))
L = mat((2,3,1),(3,2,-1))
R = mat((0,3,1),(3,0,-d**(-2)))
T = mat((1,2,1),(2,1,-1))
H = S.Matrix([[1,0,1,0],[0,1,0,1],[1,0,-1,0],[0,1,0,-1]])
J = S.diag(1,1,1/d,1/d)*H
equations = [A+B/d,C+E/d,P+d*L,R-T/d,A-B/d+m*(C-E/d),b*(P-d*L)+c*(R+T/d)]
F = [(H*eq*J*d/2).applyfunc(S.factor) for eq in equations]
rows = [S.Matrix([f[i,i^g] for i in range(4)]) for f,g in zip(F,[0,0,1,1,2,3])]
u,v,u1,v1 = rows[4]
w,t,w1,t1 = rows[5]
T0 = S.Matrix([[-1,0],[-2*(d+1),-1]])
U = S.Matrix([[u1*w,-u*t1],[-v*w1,v1*t]])
V = S.Matrix([[u*w1,-u1*t],[-v1*w,v*t1]])
M = (T0.inv()*V).row_join(U).col_join(V.row_join(T0*U)).applyfunc(S.factor)
alpha = S.Matrix([u,-v,u1,-v1])
beta = S.Matrix([w,-t,w1,-t1])
G = [M,M.T,alpha*beta.T,beta*alpha.T]
assert S.cancel(U.det() - 2*(d-1)*N/d)==0
assert S.Matrix.hstack(*rows[:2],M).rank()==2
assert S.Matrix.hstack(*rows[2:4],M.T).rank()==2
# Determinant from the mixed locus of the point correspondence
r = S.symbols('r')
h = r*(d+1)
a, z = -(d**2*b+c*r), -(d**2*b*r+c)
left = a*(z+d*b*h)*(1-d*r**2-m*r) - z*(a+c*h)*(1-r**2/d+m*r/d)
assert S.cancel(left-r*(d+1)*(r**2-1)*N)==0

def support_test(blocks, mask):
    # Words with guaranteed nonzero coefficients.
    support = set()
    for i,j,g in product(range(4),repeat=3):
        ii,jj = (j,i) if g%2 else (i,j)
        if g<2 and ii%2 and (ii^jj)<2 and jj not in mask:
            continue
        val = S.factor(blocks[g][i,j])
        if val==0:
            continue
        for term in S.fraction(val):
            for factor,_ in S.factor_list(term)[1]:
                assert factor in (d,d-1,d+1,d-1+m,d-1-m,d*b+c,d*b-c,d**2*b+c,d**2*b-c) or -factor in (
                    d,d-1,d+1,d-1+m,d-1-m,d*b+c,d*b-c,d**2*b+c,d**2*b-c), factor
        support.add((i,i^g,j,j^g^1))
    covered = set()
    for p,q in product(permutations(range(4)),repeat=2):
        words = {(i,p[i],q[i],1^i^p[i]^q[i]) for i in range(4)}
        if words<=support and len({a[3] for a in words})==4:
            covered.update(words)
    incidence = S.Matrix([[int(a[k]==i) for k,i in product(range(4),repeat=2)] for a in covered])
    assert incidence.rank()==13
    return len(support),len(covered)

special = [-d,-d**2,d,d**2]
for mu,nu in product([m,1-d,d-1],[None]+special):
    sub = {m:mu}
    if nu is not None:
        sub.update({b:1,c:nu})
    if N.subs(sub).expand()==0:
        continue
    mask = range(4) if mu!=m else ([] if nu is None else [special.index(nu)])
    sizes = support_test([block.subs(sub) for block in G],mask)
    print("m =",mu,"n =",nu,"guaranteed, covered =",sizes)
# The generic excluded divisor. Every word has nonzero coefficient.
psi = (c**2-d**3*b**2)/(d*b*c)
for block in G:
    for val in block:
        val = S.factor(val.subs(m,psi))
        assert val!=0
        for term in S.fraction(val):
            for factor,_ in S.factor_list(term)[1]:
                pool = (d,b,c,d*b+c,d*b-c,d**2*b+c,d**2*b-c)
                assert factor in pool or -factor in pool
assert M.subs(m,psi).rank()==1
print("All tests passed")

# Intermediate valuation of 1/m. Keep homogeneous top terms after balancing.
square = [S.zeros(4) for _ in G]
for i,j,g in product(range(4),repeat=3):
    val = G[g][i,j]
    square[g][i,j] = S.factor(val.diff(m) if (j if g%2 else i)%2 else val.subs(m,0))
assert S.cancel(square[0].extract([0,1],[2,3]).det() - 2*(d-1)*b*c)==0
for nu in [None]+special:
    sub = {} if nu is None else {b:1,c:nu}
    sizes = support_test([block.subs(sub) for block in square],range(4))
    assert sizes==((64,64) if nu is None else (48,44))
for sub in ({b:0,c:1},{b:1,c:0}):
    assert square[0].subs(sub).rank()==1
print("Intermediate square cases passed")

# Checks additional to the support calculation. Full, signed and dual evaluations.
def zero(matrix):
    assert all(S.cancel(value)==0 for value in matrix)

def rot(rho):
    return S.Matrix([[0,1,0,0],[0,0,h0,0],[0,0,0,1],[h0/rho,0,0,0]])

h0 = S.Symbol("h0")
def quarter(mat):
    return rot(1).T*mat*rot(d**2)

def half(mat):
    return quarter(quarter(mat))/h0**2

for left,right in ((A,B/d**2),(C,E/d**2),(P,L),(R,-T/d**2)):
    zero(half(left)-right)
    zero(half(right)-left/d**2)
zero(quarter(P-d*L)-h0*d*(R+T/d))
zero(quarter(R+T/d)+h0*(P-d*L)/d**2)
X02 = mat((0,2,1),(2,0,-1/d))
X13 = C-E/d
zero(quarter(X02)-X13)
zero(quarter(X13)+h0**2*X02/d)
data = [
    [1,-d-1,-1,-d-1],[0,1,0,-1],[d,-d,d,-d],[1,-1/d,-1,1/d],
    [-1,1-d-m,1,1-d+m],[d*b-c,-(d**2*b+c)/d,d*b+c,-(d**2*b-c)/d]]
for f,g,coeff in zip(F,[0,0,1,1,2,3],data):
    zero(f-mat(*((i,i^g,coeff[i]) for i in range(4))))
    signed = S.Matrix(4,4,lambda i,j: (-1)**(((i//2)^(j//2))*(j%2))*f[i,j])
    target = coeff if g<2 else (alpha if g==2 else -beta)
    zero(signed-mat(*((i,i^g,target[i]) for i in range(4))))
for g,miss in [(0,[0,2]),(1,None)]:
    G0 = S.Matrix.hstack(*rows[2*g:2*g+2])
    for i in range(4):
        for j in range(i+1,4):
            val = S.factor(G0[[i,j],:].det())
            if [i,j]==miss:
                assert val==0
            else:
                for term in S.fraction(val):
                    assert term!=0
                    for factor,_ in S.factor_list(term)[1]:
                        assert factor in (d,d-1,d+1)
x0,x1,x2,x3 = S.symbols('x0 x1 x2 x3')
point = S.Matrix([x0,x1,x2,x3])
choices = [(('023','123'),{}),(('023','012'),{x1:0}),
           (('012','012'),{x3:0}),(('123','023'),{x1:0,x3:0})]
for kind in ['digon','square']:
    thick = F[:4]
    if kind=='square':
        thick[0] = S.diag(1,0,-1,0)
    for transp in (False,True):
        J0 = S.Matrix.hstack(*[(f.T if transp else f)*point for f in thick])
        expected = ([2*x1*x3**2,-d*x0*x3**2,-d*x1**2*x2,-2*d*x0*x2**2] if transp
                    else [2*d*x1*x3**2,d*x0*x3**2,d*x1**2*x2,-2*x0*x2**2])
        for ((rr,cc),sub),goal in zip(choices,expected):
            det = J0.extract(list(map(int,rr)),list(map(int,cc))).det().subs(sub)
            assert S.cancel(det-goal)==0
    current = list(equations)
    if kind=='square':
        current[0]=mat((0,2,1),(2,0,1/d))
        current[4]=X02+X13
    # Each of two pairs of residual lines carries two bilinear equations.
    for e in (1,-1):
        L0 = S.Matrix([[1,0],[0,1],[e,0],[0,e]])
        R0 = S.Matrix([[1,0],[0,1],[-e/d,0],[0,-e/d]])
        for f in current[:4]:
            zero(L0.T*f*R0)
        goal = S.diag(1,e*(d-1)+m if kind=='digon' else 1)
        zero(L0.T*current[4]*R0+2*e*goal/d)
        goal = S.Matrix([[0,d*b-e*c],[-d*b-e*c/d,0]])
        zero(L0.T*current[5]*R0-2*goal/d)
print("Signs, twists, thick minors and residual graph equations passed")


def polar_corner():
    """Check the change of frame, the determinant and the tacnode equations."""
    delta, h, f = S.symbols("delta h f", nonzero=True)
    A = S.Matrix([[4, delta-h], [delta+h, (delta**2-f-h**2)/4]])
    assert S.expand(A.det()+f)==0
    t, k = -h/(8*delta), (delta**2-1-h**2)/(64*delta**2)
    assert S.cancel(k+t**2-S.Rational(1,64)+1/(64*delta**2))==0
    a, b = t-S.Rational(1,8), t+S.Rational(1,8)
    scale = S.diag(2,4*delta)
    zero(scale*S.Matrix([[1,b],[-a,k]])*scale-A.subs(f,1))
    t,k,y,w=S.symbols("t k y w")
    a,b=t-S.Rational(1,8), t+S.Rational(1,8)
    v=y-w/4
    x=y*v+k*w**2+b*y*w-a*w*v
    X=y*v+k*w**2-b*y*w+a*w*v
    C=S.Matrix([[b,-k],[1,a]])/2
    assert S.expand(4*C.det()-k-a*b)==0
    zero(S.Matrix([x*v-(y+w/4)*X,x*w-w*X])-w**2*C*S.Matrix([y,w]))
    # Both orientations of a pair, followed by the other pair.
    for e,l1,l2,k1,k2 in product(range(4),range(-2,3),range(-2,3),range(-2,3),range(-2,3)):
        if l1>l2 or k1>k2:
            continue
        wts=(l1,l2,k1,k2)
        cost={(i,j):wts[i]+wts[j]+e*(i//2==j//2) for i in range(4) for j in range(i+1,4)}
        active=[set(pair) for pair,v in cost.items() if v==min(cost.values())]
        if set.intersection(*active):
            continue
        if l1<l2:
            assert k1==k2 and l1==k1+e and 1 not in set.union(*active)
        elif k1==k2:
            assert abs(k1-l1)<=e
    print("Ribbon determinant, tacnode equations and bounded Pluecker weight examples passed")


polar_corner()

# Compare relation spaces in the polygon charts over the function field.
x,y,z,w,X,Y,Z,W=S.symbols('x y z w X Y Z W')
m,n,d=S.symbols('m n d',nonzero=True)
l=S.sqrt(1/d)
D=d**2
i=S.I
def block(d,coords,quad=False):
    x,y,z,w,X,Y,Z,W=coords
    A,B,C,E=x*Z-y*Y-w*W,z*X-y*Y-d**2*w*W,y*W,w*Y
    if quad:A,B=x*Z,z*X
    P,L,R,T=x*Y-y*X,z*W-w*Z,x*W-w*X/d**2,y*Z-z*Y
    return (A+B/d,C+E/d,P+d*L,R-T/d,A-B/d,C-E/d,P-d*L,R+T/d)
def test(quad,mode,coords,ratio,dp,mp,np):
    coords=tuple(v if j%2==0 else ratio*v for j,v in enumerate(coords))
    f,g,p,r,h,k,u,v=block(d,(x,y,z,w,X,Y,Z,W),quad)
    a,b,c,e,j,l,s,t=block(dp,coords,quad)
    target=(f,g,p,r,h+(1 if quad else m)*k,u+n*v)
    rows=(a,b,c,e,j+(1 if quad else mp)*l,s+np*t)
    def mv(row):
        poly=S.Poly(row,x,y,z,w,X,Y,Z,W)
        return [poly.coeff_monomial(A*B) for A in (x,y,z,w) for B in (X,Y,Z,W)]
    m0=S.Matrix([mv(q) for q in target]); m1=S.Matrix([mv(q) for q in rows])
    piv=m0.rref()[1]
    fac=m1[:,piv]*m0[:,piv].inv()
    assert all(S.simplify(q)==0 for q in fac*m0-m1), (quad,mode,fac*m0-m1)
    print(quad,mode,S.factor(fac.det()))
for q in (False,True):
    test(q,'B',(x,w,z,y,X/D,W,Z,Y),S.sqrt(-1/d) if q else 1,1/d,-m/d,1/n)
    test(q,'C',(l*X,Y,Z/l,d*W,l*x,y,z/l,d*w),l if q else 1,1/d,m/d,n/d**3)
    test(q,'S',(z,w,x,y,d*Z,d*W,X/d,Y/d),1,d,m,n)
test(False,'R',(i*x,y,-i*z,-w,i*X,Y,-i*Z,-W),1,d,-m,-n)
test(True,'rot',(y,z,w,x,Y,Z,W,X/D),S.sqrt(-d),d,m,-d**3/n)
test(True,'diag',(x,y,-z,-w,X,Y,-Z,-W),1,d,m,-n)

def quotient_check():
    u=(n-d**3/n)/d
    J,B,C=(m+u)/(m-u), 2/(m-u), -2*m*u/(m-u)
    U,V=d*B**2,C**2/d
    assert S.cancel(U*V-(1-J**2)**2)==0
    assert S.cancel((J-1)**2+4*U-B**2*(n**2+d**3)**2/(d**2*n**2))==0
    for perm in ({m:-m,n:-n},{d:1/d,m:-m/d,n:1/n},{n:-d**3/n}):
        for p in (d+1/d,J,U,V):
            assert S.cancel(p.xreplace(perm)-p)==0
    print("Stable polygon invariants, gluing and period-one equation passed")


quotient_check()
