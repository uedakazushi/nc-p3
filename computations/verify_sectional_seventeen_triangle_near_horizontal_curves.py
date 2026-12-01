"""Exact checks for the horizontal curves in the nested two-centre coplanar flags."""
from functools import reduce

import sympy as s
import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as v

x, y = v.x, v.y
u, T = s.symbols("u T")
L, B, m = y-5*x, y-x*x, x-3
directions = [(1,2),(1,4),(0,1)]
bs = [v.b1,v.b2,v.b3]
jets = [(b,w,1) for b,w in zip(bs,directions)]
quartics, _ = v.data(True, False, 'after-d')
Q, K = s.cancel(quartics[1]/B), s.cancel(quartics[2]/m)
Qspace = v.linear_system(2,v.values([v.b3,v.c])+jets[2:])
Q1 = Qspace[0]+2*Qspace[1]
cspace = v.linear_system(3,v.values(bs)+jets)
mat = s.Matrix([[s.Poly(h,x,y).coeff_monomial((i,j)) for i in range(4)
                 for j in range(4-i)] for h in [B*m,*cspace]])
C = [cspace[j-1] for j in mat.T.rref()[1] if j]
assert len(C) == 3
assert s.expand((Q+T*Q1).subs(x,3)-3*(T+34)*(y-1)**2) == 0
assert s.Poly((Q+T*Q1).subs(y,5*x),x).nth(1) == -59*T-1094


def normalized(forms):
    ps = [s.Poly(f,u,domain=s.QQ) for f in forms]
    div = reduce(s.gcd,ps)
    return [g.exquo(div).as_expr() for g in ps]


for i,b in enumerate(bs):
    direction = y if i < 2 else x
    bsub = {x:b[0],y:b[1]}
    def ratio(f):
        return s.diff(f,direction).subs(bsub)/s.diff(L*B*m,direction).subs(bsub)
    plane = s.factor(K-ratio(m*K)*L*B)
    pieces = [(f,k) for f,k in s.factor_list(plane)[1]]
    assert sorted([(s.Poly(f,x,y).total_degree(),k) for f,k in pieces]) == (
        [(1,1),(2,1)] if i < 2 else [(3,1)])
    curve = max((f for f,k in pieces),key=lambda f:s.Poly(f,x,y).total_degree())
    if i < 2:
        assert curve.subs({x:bs[2][0],y:bs[2][1]}) != 0
    ray = s.Poly(curve.subs(y,u*x),x)
    d = ray.degree()
    assert all(ray.nth(j) == 0 for j in range(d-1))
    X,Y,Z = normalized([-ray.nth(d-1),-u*ray.nth(d-1),ray.nth(d)])
    assert max(s.degree(z,u) for z in [X,Y,Z]) == d

    def on(form,deg):
        return s.factor(sum(q*X**a*Y**b*Z**(deg-a-b)
                            for (a,b),q in s.Poly(form,x,y).terms()))
    vals = normalized([on(z-ratio(B*z)*L*m,2) for z in [Q,Q1]])
    assert max(s.degree(f,u) for f in vals) == 2
    rows = normalized([on(z-ratio(L*z)*B*m,3) for z in C])
    assert max(s.degree(f,u) for f in rows) == (2 if i < 2 else 3)
    fM = X-3*Z
    if i == 2:
        fM = s.cancel(fM/(3*u-1))
    fM = s.Poly(fM,u).monic()
    fC = s.Poly(X,u).monic()
    qM = s.Poly(vals[0]-34*vals[1],u).monic()
    qC = s.Poly(59*vals[0]-1094*vals[1],u).monic()
    assert qM == fM and fM.degree() == 2 and s.gcd(fM,fM.diff()).degree() == 0
    assert qC.degree() == 2 and s.gcd(qC,qC.diff()).degree() == 0
    assert qC.rem(fC).is_zero and fC.degree() == (1 if i < 2 else 2)
    assert s.gcd(fM,fC).degree() == 0
    Cc = [z.subs({x:0,y:0}) for z in C]
    for a in range(3):
        for b1 in range(a):
            assert s.Poly(rows[a]*Cc[b1]-rows[b1]*Cc[a],u).rem(fC).is_zero
    print(i+1, s.factor(qM.as_expr()), s.factor(qC.as_expr()))
