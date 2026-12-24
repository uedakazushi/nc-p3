"""Tate s-torsion cusp (nc-p3 v1.8). Run with Python 3 and SymPy."""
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


def stable_plus():
    """Polarizations collide at d=+1. Verify both cut matrices and support table."""
    d,m,b,c = S.symbols('d m b c')
    p,q=b+c,b-c
    for source,tau,mu in ((G,1,m),(square,0,1)):
        blocks=[z.subs(d,1) for z in source]
        H=S.Matrix([[p,-p,q,-q],
                    [mu*q-4*tau*p,4*tau*p-mu*q,mu*p,-mu*p],
                    [-p,p,-q,q],
                    [-mu*q,mu*q,-mu*p-4*tau*q,mu*p+4*tau*q]])
        L=S.Matrix([-1,mu,1,-mu])*S.Matrix([[q,p,p,q]])
        for actual,expected in zip(blocks,[H,H.T,L,L.T]):
            assert all(S.expand(x)==0 for x in actual-expected)
        delta=tau*(b**2-c**2)+mu*b*c
        assert S.expand(H.extract([0,1],[0,2]).det()-4*delta)==0
        for h,k in product((1,0) if tau else (1,), (2,1,-1)):
            if h==0 and k!=2:
                continue
            # After deleting the possible cancellations at 10,11,32,33
            # all retained entries are constants or monomials in mu,p,q.
            mask=[] if tau and h and k==2 else range(4)
            sizes=support_test([z.subs({m:h,b:1,c:k}) for z in blocks],mask)
            expected=((56,56) if mask==[] else
                      (40,40) if not h else
                      (36,32) if tau else
                      (64,64) if k==2 else (32,32))
            assert sizes==expected, (tau,h,k,sizes)
    print("d=+1 cut minors, digon and square support table passed")


stable_plus()


def negative_root():
    """Exact central coefficients and exceptional chart at d -> -1."""
    import sympy as S
    d,z,delta,l,f,m,n,b,c = S.symbols("d z delta l f m n b c")
    H0 = S.Matrix([[1,-1-d,-1,-1-d],[0,1,0,-1]])
    H1 = S.Matrix([[d,-d,d,-d],[1,-1/d,-1,1/d]])
    T0 = (H0[:,:2].inv()*H0[:,2:]).applyfunc(S.cancel)
    T1 = (H1[:,:2].inv()*H1[:,2:]).applyfunc(S.cancel)
    assert T0==S.Matrix([[-1,-2*(d+1)],[0,-1]])
    assert T1.diff(d).subs(d,-1)==S.Matrix([[1,-1],[1,-1]])/2
    ds, ns = -1+delta*z, 1+l*z
    L, K = delta+l, -2*delta-l
    assert S.expand((ds+ns)/z-L)==0
    assert S.cancel((-(ds**2-ns)/ds).diff(z).subs(z,0)-K)==0
    A = (m-2)*(c-b)**2
    B = (m+2)*(c+b)**2
    assert S.expand(A-B+4*(b**2+c**2+m*b*c))==0
    assert S.expand((c-b)**2-(c+b)**2+4*b*c)==0
    M = f+L*K
    t, h = (K-L)/(8*delta), M/(16*delta**2)
    assert S.cancel(h+t**2-S.Rational(1,64)-f/(16*delta**2))==0
    assert S.cancel(t+S.Rational(1,8)+L/(4*delta))==0
    assert S.cancel(t-S.Rational(1,8)-K/(4*delta))==0
    R=S.Matrix([[1,2],[1,-2]])
    assert R*S.Matrix([[0,2],[S.Rational(1,2),0]])==S.diag(1,-1)*R
    print("Other torsion at d=-1: mixed transfers, determinants and ribbon coordinates passed")


negative_root()


def polygon_normal_coordinate():
    """Pluecker ratios, branch discriminants and the elliptic j-invariant."""
    u, v, x, y, t, a, h, d = S.symbols('u v x y t a h d')
    # v0=X, v1=Y, v2=X+uY, v3=X+vY; t=lambda*p23/p01.
    discr = S.discriminant(x - t*(x+u)*(x+v)/(v-u), x)
    r = -u/(v-u)
    assert S.cancel(discr - (1+2*(2*r-1)*t+t**2)) == 0
    z = ((a-h)/(a*h-1))**2
    r0 = (2-a-1/a)/4
    r1 = (2+h+1/h)/4
    psi = r0*(1-r0)*r1*(1-r1)/(1-r0-r1)**2
    assert S.cancel((1-z)**2/z-16*psi) == 0
    w = (1-t)**2/(16*t)
    assert S.cancel(16*(1+14*t+t**2)**3/(t*(1-t)**4)
                    - 256*(1+w)**3/w**2) == 0
    F = S.Matrix([[d,-d,d,-d],[1,-1/d,-1,1/d]])
    def minor(i,j):
        return F[:,[i,j]].det()
    assert S.cancel(minor(0,2)*minor(1,3)/(minor(0,1)*minor(2,3))
                    + 4*d/(d-1)**2) == 0
    # Even-thick half: mixed minors are units in both planes for all d.
    for c in (d+1,1-d):
        F = S.Matrix([[1,-1,-c,-c],[0,0,1,-1]])
        assert minor(0,1) == 0
        assert all(minor(i,j)**2==1 for i in (0,1) for j in (2,3))
    print("Thick planes, branch quadratics, normal coordinate and j passed")


def good_collision():
    """Good reduction with both weak coefficients vanishing."""
    u,v,b,q,U,V,B,Q,L,K,f,delta = S.symbols("u v b q U V B Q L K f delta")
    M = f+L*K
    rel1 = u*U-v*V-b*B-M*q*Q
    rel2 = u*V-v*U-L*b*Q-K*q*B
    for e in (1,-1):
        assert S.expand((u+e*v)*(U-e*V)-b*B+e*(L*b*Q+K*q*B)-M*q*Q
                        -rel1+e*rel2)==0
        assert S.expand((u+e*v)*B-(b+e*delta*q)*(U+e*V)
                        -(u*B-b*U-delta*q*V)-e*(v*B-b*V-delta*q*U))==0
    # t_*= (K-L)/(8 delta), H_*= f/(16 delta^2)
    assert S.cancel(((K-L)**2/64+M/16-(K+L)**2/64)-f/16)==0
    print("Good reduction: simultaneous collision and ribbon invariant passed")


polygon_normal_coordinate()
good_collision()


def marked_pencil():
    """Equations of the marked pencil, the two thick planes and the germ at o."""
    A,B,r,s,a,c = S.symbols("A B r s a c")
    psi = B/(A**2-4*B)
    z = (A+2*S.sqrt(B))/(A-2*S.sqrt(B))
    assert S.cancel((1-z)**2/(16*z)-psi)==0
    j = 256*(1+c)**3/c**2
    assert S.cancel(j.subs(c,psi)-256*(A**2-3*B)**3/(B**2*(A**2-4*B)))==0
    assert S.cancel(j-(16/c+16)**3/(16/c))==0
    assert S.cancel((j-1728)*c**2-64*(c-2)**2*(4*c+1))==0
    assert S.cancel(S.diff(j,c)-256*(1+c)**2*(c-2)/c**3)==0

    first = S.Matrix([[1,a*r,-1,0],[a*s,1,0,-1]])
    def ratio(matrix):
        def p(i,k):
            return matrix[:,[i,k]].det()
        return p(0,2)*p(1,3)/(p(0,1)*p(2,3))
    for value in (ratio(first),1-ratio(first[:,[0,1,3,2]])):
        assert S.cancel(value+a**2*r*s/(1-a**2*r*s))==0
    x,y = S.symbols("r0 r1")
    den = 1-x-y
    num = den+2*x*y
    assert S.expand(num**2-den**2-4*x*(1-x)*y*(1-y))==0

    C,X,Y,H,V = S.symbols("C X Y H V")
    p = S.Matrix([[0,s],[r,0]])
    f = S.Matrix([[0,-A],[C,0]])
    chi,zeta = p.det(),f.det()
    eta = S.expand(((p+f).det()-chi-zeta)/2)
    assert S.expand(2*eta-r*A+s*C)==0
    K = S.Matrix([eta**2,zeta])*S.Matrix([[Y**2,-S.I*X**2]])
    L = S.Matrix([[1,-chi],[0,1]])*K
    assert S.expand(L.det())==0
    assert S.expand(L[0,1]+S.I*(r*A+s*C)**2*X**2/4)==0
    assert S.cancel(j.subs(c,(H**2-V)/(4*V))
                    -64*(H**2+3*V)**3/(V*(H**2-V)**2))==0

    # The axes require a nonzero next coefficient in V. Include the double member.
    t = S.Symbol("t")
    directions = ((0,1),(1,0),(1,2))
    for (i,k),(l,h) in product(directions,repeat=2):
        leading = S.Matrix([i,k])*S.Matrix([[l,h]])
        curve = t**4*S.Matrix([i+t,k])*S.Matrix([[l,h+t]])
        assert curve.det().expand()==0 and curve[0,1]!=0
        assert (curve/t**4).applyfunc(lambda v: v.expand().subs(t,0))==leading
        for value in (0,-S.Rational(1,4),2,1/t**3):
            square = S.expand((1+4*value)*curve[0,1])
            assert square.subs(t,0)==0
            assert S.cancel((square-curve[0,1])/(4*curve[0,1])-value)==0
    print("Marked pencil, resonant slice and 36 arc identities passed")


marked_pencil()


def nodal_pinch():
    """Inverse of the nodal chart and the two boundary strata at x=2."""
    d,Y,R,delta,h = S.symbols("d Y R delta h")
    D = d**2
    x,k = D+1/D,d+1/d
    z = 2*Y*R/d
    u = (x-2)*R
    sigma = z-2*k*R
    y,b = sigma**2,k*sigma
    w = u*b
    A = (x+2)/(x-2)
    B = A+b/(2*u)
    C = 2*B-A+(x-2)*y/(4*u**2)
    for expr in (k**2-x-2, w**2-(x+2)*y*u**2, A-((D+1)/(D-1))**2,
                 B-(D+1)*Y/(D-1)**2,C-Y**2/(D-1)**2,
                 (x-2)/(4*u)-1/(4*R),2*(k-2)*R-2*u/(k+2),
                 (d-1)**2*R-D*u/(d+1)**2):
        assert S.cancel(expr)==0
    p,r = S.symbols("p r")
    assert S.cancel((z-4*R-1-2*(p-d*r)**2*R/d).subs(
        {Y:p**2+D*r**2,R:1/(4*(p*r-1))}))==0
    u0 = 4*delta**2
    b0 = 2*(1+2*h**2-u0/2)
    t2 = (b0-2+u0)/(64*u0)
    hstar = (delta**2-1-h**2)/(64*delta**2)
    assert S.cancel(t2-(-h/(8*delta))**2)==0
    assert S.cancel(hstar+t2-S.Rational(1,64)+1/(16*u0))==0
    # Quotient at T0=0 where the two branches are interchanged.
    U,V,s = S.symbols("U V sigma")
    assert S.expand((s*(U-V))**2-s**2*(U+V)**2+4*s**2*U*V)==0
    print("Nodal chart, conductor equation, ribbon coordinates and quotient passed")


nodal_pinch()
