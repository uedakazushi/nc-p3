"""Two closed incidence obstructions on the proper through-c conic-cut pencil."""
import sympy as sp
import verify_sectional_seventeen_triangle_exact_cross_pencils as data

x,y,p=data.x,data.y,data.p
B,L,m=data.B,data.L,data.m
Q,K,C=map(data.choose,(data.Q,data.K,data.C))
dQ=data.Q[0]+2*data.Q[1]
u,s=sp.symbols('u s')
flags=[(pt,dr,[int(j==2)+int(j==0),int(j==2)-int(j==0)],
                 [int(j!=2)+int(j==0),int(j!=2)-int(j==0)])
       for j,(pt,dr) in enumerate(data.jets)]
flags+= [(data.c,(1,5),[0],[2]),(data.d,(1,5),[1],[1])]
def mod(a):
    a=sp.Rational(a)
    return int(a.p)*pow(int(a.q)%p,-1,p)%p

def residuals(t):
    f=Q+mod(t)*dQ
    at={x:1,y:1}
    def ratio(g):return mod(g.diff(y).subs(at)/(L*B*m).diff(y).subs(at))
    return (f-ratio(B*f)*L*m, K-ratio(m*K)*L*B, C-ratio(L*C)*B*m)

def exceptionals(f,z,dr,w):
    across=(0,1)
    xy=[a+s*(b+u*h) for a,b,h in zip(z,dr,across)]
    t=sp.Poly(f.subs({x:xy[0],y:xy[1]},simultaneous=True),s,u,modulus=p)
    first=min(i for i,j in t.monoms())
    if len(w)==1:return [first-w[0]]
    following=min(i-first+j for i,j in t.monoms())
    return [first-w[0],first+following-sum(w)]

for t in [-sp.Rational(805,41),sp.Rational(123359,12633)]:
    a,j,v=residuals(t)
    poly=lambda f:sp.Poly(f,x,y,modulus=p)
    assert sp.gcd(poly(a),poly(j)).total_degree()==0
    assert (poly(a).total_degree(),poly(j).total_degree())==(2,3)
    for pt,dr,qa,kj in flags:
        ap=exceptionals(a,pt,dr,qa);jp=exceptionals(j,pt,dr,kj)
        assert all(min(e,f)==0 for e,f in zip(ap,jp))
    if t>0:
        g=sp.groebner([u*L*B*m-1,a,j],u,y,x,order='lex',modulus=p)
        h=sp.Poly(x**3-43*x*x-322*x-206,x,modulus=p)
        assert sp.Poly(g.polys[-1].as_expr(),x,modulus=p)==h
        assert sp.gcd(h,h.diff()).degree()==0
        assert sp.groebner([u*L*B*m-1,a,j,v],u,y,x,order='lex',modulus=p).polys[-1].as_expr()==1
    else:
        assert poly(a).rem(poly(m)).is_zero
        assert sp.Poly(j.subs({x:3*s,y:s}),s,modulus=p).monic()==sp.Poly(s*s*(s+423),s,modulus=p)
        assert sp.Poly(C.subs({x:3*s,y:s}),s,modulus=p).monic()==sp.Poly((s-1)**2*(s+389),s,modulus=p)
        assert mod(L.subs({x:-3*423,y:-423}))!=0
        assert mod(C.subs({x:0,y:0}))!=0
        tangent=sp.Poly(j.subs({x:s,y:s*u}),s).nth(2)
        tangent=sp.Poly(tangent,u,modulus=p)
        assert tangent.degree()==2 and sp.gcd(tangent,tangent.diff()).degree()==0
        assert int(tangent.eval(5))%p==294
    print('No residual first-prior point at',t)
