"""Check the three-sheet kernel rank test and the cubic pole-fiber obstruction."""
import sympy as sp

def main():
    vs=sp.symbols("v:3",nonzero=True)
    a,b=sp.symbols("a b")
    d=sp.prod(vs)
    e=sum(vs[i]*vs[j] for i in range(3) for j in range(i+1,3))
    us=[d/v-e/2 for v in vs]
    basis=sp.Matrix([[1,1/v,v] for v in vs])
    assert sp.factor(basis.det())!=0
    cols=sp.Matrix([[1,u,(a+b/v)*v] for u,v in zip(us,vs)])
    assert sp.cancel(cols.det()-a*d*basis.det())==0
    z,t=sp.symbols("z t")
    S=z*z+z*t+3*t*t
    V=z*z+sp.Rational(2,3)*z*t+t*t
    c=(z*S,t*V)
    assert sp.gcd(*c)==1 and (c[0].subs(z,0),c[1].subs(t,0))==(0,0)
    assert c[1].subs(z,0)!=0 and c[0].subs(t,0)!=0
    assert sp.gcd(S,z*t)==1
    X=sp.symbols("X")
    cubic=sp.Poly(X**3-X-1,X,domain=sp.QQ)
    inv=sp.invert(sp.Poly(X,X,domain=sp.QQ),cubic)
    def vector(poly):
        reduced=sp.Poly(poly,X,domain=sp.QQ)%cubic
        return sp.Matrix([reduced.nth(i) for i in range(3)])
    one=vector(1)
    for scalar,expected in ((0,2),(1,3)):
        rho=scalar+2*inv.as_expr()
        assert sp.Matrix.hstack(one,vector(inv.as_expr()),vector(rho),vector(rho*X)).rank()==expected
    # Four distinct conic points form a projective frame.
    frame=sp.Matrix([[i*i,i,1] for i in range(4)])
    for i in range(4):
        assert frame.extract([j for j in range(4) if j!=i],[0,1,2]).det()!=0
    print("PASS: three-sheet rank forces descent, with the two poles in different cubic fibers")

if __name__=="__main__":
    main()
