"""Exceptional chains, adjugate forms, cone pencils and isogenies."""
import sympy as sp

from reflection_discriminant import T, S, X, Y, Z, cones, cubic_cone


def chains():
    for m in range(1,11):
        n = 2*m-1
        gram = sp.Matrix(n,n,lambda i,j: -2 if i==j else int(abs(i-j)==1))
        cycle = sp.Matrix([min(j,2*m-j) for j in range(1,2*m)])
        assert abs(gram.det())==2*m
        assert gram*cycle==-2*sp.eye(n).col(m-1)
        assert cycle.dot(gram*cycle)==-2*m
        assert (gram.inv()*sp.eye(n).col(m-1)).applyfunc(lambda t: 2*t)==-cycle
        assert all(int(x)%2==i%2 for i,x in enumerate(cycle,1))
    for d, total, chi in [(3,4,1), (4,10,2)]:
        a2 = sp.Rational((d-1)**2*d-2*total,4)
        ah = sp.Rational((d-1)*d,2)
        n = sp.Symbol("n")
        poly = chi + (a2+2*n*ah+n*n*d-(d-4)*(ah+n*d))/2
        assert sp.expand(poly - d*(n+1)*(n+2)/2)==0


def two_block():
    a, b, c, d, s, r = sp.symbols("a b c d s r")
    M = cones(a,b,c,d)
    U, V = M[:2,:2].det(), M[2:,2:].det()
    assert sp.expand(sp.hessian(s*U+r*V,T).det()
                     -s*r*(s-4*c*d*r)*(r-4*a*b*s))==0
    assert sp.expand(M.det()-U*V)==0
    for u, w, z in [(0,0,0),(1,0,0),(0,1,1),(1,1,0),(1,1,1)]:
        A = cones(u,0,w,z)
        assert A.subs(dict(zip(T,[0,0,0,1],strict=True))).rank()==1
        assert sp.Matrix([list(A.diff(t)) for t in T]).rank()==4
    x, t = sp.symbols("x t")
    u = x-(1+t)+t/x
    v2 = x*(x-1)*(x-t)*(1-t/x**2)**2
    assert sp.cancel(v2-u*(u*u+2*(1+t)*u+(1-t)**2))==0
    def j(p,q):
        return 256*(p*p-3*q)**3/(q*q*(p*p-4*q))
    assert sp.cancel(j(2*(1+t),(1-t)**2)
                     -16*(1+14*t+t*t)**3/(t*(1-t)**4))==0
    assert sp.cancel(j(-1-t,t)-256*(1-t+t*t)**3/(t*t*(1-t)**2))==0


def three_block():
    for t in [-1,2,3,5,sp.Rational(2,7)]:
        for a in [0,1,t]:
            Q = cubic_cone(t,a)
            assert sp.expand(Q.det()-S*(Y*Y*Z-X*(X-Z)*(X-t*Z)))==0
            g = Q[1:,1:].adjugate()[0,0]
            assert sp.expand((X-a*Z)*g+X*(X-Z)*(X-t*Z))==0
            assert sp.Matrix([list(Q.diff(z)) for z in (S,X,Y,Z)]).rank()==4


if __name__ == "__main__":
    chains()
    two_block()
    three_block()
    print("10 exceptional chains and two Hilbert polynomials")
    print("symbolic pencil, five polygons, isogeny and j-invariants")
    print("15 plane and cubic matrices, including complementary adjugate entries")
