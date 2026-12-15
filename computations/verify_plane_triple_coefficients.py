"""Triple tangent: compare both pairings before solving, over QQ."""
from itertools import product
import sympy as sp

a,b,c,d,e,f,g,h = A = sp.symbols('a b c d e f g h')
t,p,q,r,w = sp.symbols('t p q r w')
C = sp.symbols('C:4')
X = sp.symbols('x:4')


def compare():
    def factor(i, k):
        j = (i + k) % 4
        return (-1)**j * (A[2*j]*X[(i+1)%4]+A[2*j+1]*X[i]+C[j])
    F = [factor(i,3) for i in range(4)]
    E = [factor(i,2) for i in range(4)]
    diff = sp.expand(t*F[0]*F[2]+E[0]*E[2]-F[1]*F[3]-t*E[1]*E[3])
    u,v,z,l = C
    terms = [t*(h*v-c*l)+(f-e)*u, t*(d*l-g*v)+(b-a)*z,
             t*(g-h)*v+e*u-b*z, t*(c-d)*l+a*z-f*u, t*(h*d-c*g)+f*b-e*a]
    for i in range(2):
        restricted = diff.subs({X[i]:0, X[i+2]:0})
        j = 1-i
        expected = (X[j]*terms[2*j]+X[j+2]*terms[2*j+1]
                    +(-1)**j*X[j]*X[j+2]*terms[4])
        assert sp.expand(restricted-expected) == 0
    return terms


def verify(terms):
    # All binary supports up to rotations. In each feasible chart,
    # prove equality of spans over QQ[t,t^-1] in both directions.
    def check_span(system, target):
        # Every linear constraint below is an integral Laurent combination
        # of the other family. Reduce with t inverted, not over QQ(t).
        inv = sp.Symbol('inv')
        for source, dest in ((system,target),(target,system)):
            gb = sp.groebner([t*inv-1]+source,*A,t,inv,domain=sp.QQ)
            assert all(gb.reduce(expr)[1]==0 for expr in dest)

    reps = {'0000','1000','1100','1010','1110','1111'}
    assert {u[i:]+u[:i] for u in reps for i in range(4)} == set(map(''.join,product('01',repeat=4)))
    for u in sorted(reps):
        eq = [expr.subs(dict(zip(C,map(int,u)))) for expr in terms[:4]]
        if u in ('1000','1100'):
            inv = sp.Symbol('inv')
            gb = sp.groebner([t*inv-1]+eq,*A,t,inv,domain=sp.QQ)
            assert gb.reduce(e if u=='1000' else g)[1] == 0
        else:
            check_span(eq,{'0000':[], '1010':[b-a,e-a,f-a],
                           '1110':[b-a-t*g,f-a,t*h-e+a],
                           '1111':[b-e-t*(g-h),t*(d-h)-a+e,f-e-t*(c-h)]}[u])
    assert sp.diff(terms[4],d)==t*h
    raw = [p*t-r,-r-t*w,-q-r,p-r,(t-1)*r,-q*t-r,-r-w,0]
    sol = dict(zip(A,[h+x/(t-1) for x in raw]))
    gaps = [a-d,c-f,e-h,g-b]
    for gap, val in zip(gaps,(p,q,r,w)):
        assert sp.cancel(gap.xreplace(sol)-val)==0
    assert all(sp.cancel(expr.xreplace(sol))==0 for expr in eq)
    assert sp.cancel(terms[4].xreplace(sol)+t*(p*r-q*w)/(t-1))==0
    # t=1, including the common locus of the two factors.
    sub = {b:e+g-h,d:a-e+h,f:e+c-h,t:1}
    assert sp.expand(terms[4].xreplace(sub)+(e-h)*(a-c-e-g+2*h))==0
    assert [sp.expand(expr.xreplace(sub)) for expr in gaps]==[e-h,h-e,e-h,h-e]
    print('PASS: both restrictions, all supports and both ratio strata')


def check_jets():
    # Keep arbitrary quadratic changes in both entries at position 1.
    x,y,z = sp.symbols("x y z")
    i,j,k,l,m,n = sp.symbols("i j k l m n")
    x1 = x*z + (i*x**2+j*x*y+k*y**2)*z**2
    y1 = y*z + (l*x**2+m*x*y+n*y**2)*z**2
    # A=1. The cubic coefficients in question scale by 1/A.
    h0 = -(y**2+(e+f)*x*y)*z**2
    h1 = (y**2+(g+h)*x*y)*z**2
    F = x*z*x1-a*h0*y1-d*y*z*h1
    G = -h0*(b*x1+y1)-(c*x+y)*z*h1
    sub = {b:e+g-h,d:a-e+h,f:e+c-h}
    first, second = [sp.expand(expr.xreplace(sub)).coeff(z,3) for expr in (F,G)]
    assert first.coeff(y,3)==e-h
    assert second.coeff(y,3)==0 and sp.expand(second.coeff(y,2)-3*(e-h)*x)==0
    print("PASS: cubic coefficients for arbitrary quadratic tangent lifts")


def check_products():
    U = sp.symbols("U:4")
    H = sp.symbols("H:4")
    N = sp.symbols("N:4")
    mismatch = N[0]*N[2]-N[1]*N[3]
    generators = [U[i]*U[(i+1)%4]-N[i]*H[i]*H[(i+1)%4] for i in range(4)]
    gb = sp.groebner(generators,*U,*H,*N,domain=sp.QQ)
    for i in range(4):
        assert gb.reduce(sp.expand(mismatch*U[i]*sp.prod(H[j] for j in range(4) if i!=j)))[1]==0
    assert gb.reduce(sp.expand(mismatch*sp.prod(H)))[1]==0
    print("PASS: product identities without cancelling any coordinates")


if __name__ == '__main__':
    verify(compare())
    check_jets()
    check_products()
