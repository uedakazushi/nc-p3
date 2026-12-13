"""Flag rank along the moving W pencil, including all finite specializations."""
import numpy as np
from itertools import combinations
import sympy as sp
import verify_two_mark_flags as f
from verify_two_mark_flags import E,I,R,p,w,ab,det,interpolate,polynomial,value


def data(x,row,sigma=11):
    a,b,q,h = row
    e,other = map(int,np.diag(f.E))
    c = (e*((sigma-x)*a*pow(other,-1,p)-a-b)+x*b) % p
    C = np.array([[a,0],[c,b]])
    D = np.array([[h,q],[(e-x)*h-e*pow(b,-1,p)*c*q,
                         (e*a*pow(b,-1,p)-x)*q]]) % p
    W = np.array([[x,1],[x*(sigma-x)-15,sigma-x]]) % p
    r = np.array([[1,0],[2-x,1]])@R % p
    assert np.array_equal(C@D % p,w.inv(f.E)@W@D@C % p)
    assert not np.any((W@r-r@f.Y.T) % p)
    return C,D,W,r


def column(row,bound,u=I,sigma=11):
    ts,values = [],[]
    for t in range(16):
        c,d,f.W,r = data(t,row,sigma)
        if not det(d):
            continue
        ts.append(t)
        values.append([value(a,b,c,d,u,r) for a,b in ab.pairs])
        if len(ts)==4*bound+1:
            break
    assert len(ts)==4*bound+1
    for t in range(16):
        c,d,f.W,r = data(t,row,sigma)
        if not det(d):
            continue
        try:
            ratios = ab.ratios(lambda a,b:value(a,b,c,d,u,r))
        except ValueError:
            continue
        if min(ratios)>0:
            break
    else:
        raise AssertionError("no simultaneous reference point")
    out = []
    for k,h in enumerate(interpolate(ts,values).T):
        P = polynomial(h)
        assert P.eval(t)
        Q = sp.Poly(1,f.x,modulus=p)
        for factor,e in P.sqf_list()[1]:
            assert e%4==0
            Q = Q*factor**(e//4)
        Q = Q.monic()
        assert Q**4==P.monic() and Q.degree()<=bound
        scale = pow(int(Q.eval(t)),-1,p)*int(ratios[k]) % p
        out.append([int(Q.nth(i))*scale % p for i in range(4)])
    return np.array(out).T


def verify():
    rows = [[69,1,1,1],[69,1,1,0],[9,78,66,44],[44,86,9,70],
            [21,10,53,98],[74,77,72,79],[52,13,84,46],[51,38,19,93],[79,65,41,83]]
    assert 3*69 % p == 5
    old = f.W
    try:
        M = np.stack([column(row,1 if j<2 else 3) for j,row in enumerate(rows)],axis=2)
    finally:
        f.W = old
    ts = list(range(6))
    sample = [sum(pow(t,k,p)*m for k,m in enumerate(M)) % p for t in ts]
    g = sp.Poly(0,f.x,modulus=p)
    top = False
    for j in range(2,len(rows)):
        for inds in combinations(range(8),3):
            vals = [det(m[list(inds)][:,[0,1,j]]) for m in sample]
            F = polynomial(interpolate(ts,vals))
            top |= F.degree()==5
            g = g.gcd(F)
    assert top and g.degree()==0
    print("PASS: 392 quintic minors without a common projective zero over F101.")


if __name__=="__main__":
    verify()
