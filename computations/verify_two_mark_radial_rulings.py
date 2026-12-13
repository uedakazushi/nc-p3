"""Uniform flag contacts along a general common scaling, including eigenvalue one."""
import numpy as np
import sympy as sp
import verify_two_mark_flags as flags
import verify_two_mark_radial as radial
from verify_two_mark_flags import (E,I,I3,p,w,x,columns,det,interpolate,
                                   polynomial,matrix_poly,inputs)
from verify_two_mark_radial import minor_gcd

samples = [(42,30),(64,27)]
roots = [34,81,11,30]
D0 = sp.Poly((1-8*x+15*x*x)*(1-9*x+15*x*x),x,modulus=p).monic()


def split():
    W,Y = np.array([[2,1],[ -1,7]]),np.array([[5,1],[5,4]])
    flags.W,flags.Y,radial.W = W%p,Y,W%p
    flags.A,flags.B = flags.commutator_pair(w.inv(E)@Y % p)
    flags.C,flags.D = flags.commutator_pair(w.inv(E)@W % p)
    flags.R = flags.intertwiner(W,Y.T,np.array([[13,35],[62,91]]))
    flags.ab = radial.ab = flags.Flags(flags.A,flags.B)
    flags.cd = radial.cd = flags.Flags(flags.C,flags.D)
    radial.samples = samples
    assert p==101 and len(set(roots))==4 and all(not D0.eval(z) for z in roots)


def odd_rank(a,b,c,d,z):
    u,r = inputs(*samples[0])
    up = r@w.inv(b@a).T % p
    v = w.inv(u)@(I-z*E) % p
    vp = w.inv(up)@(I-z*flags.W) % p
    data = [(a,u@a,(up@a.T).T),(c,v@c,-w.inv(d)@up@a.T@b.T),
            (b,(-w.inv(a.T)@vp@d@c).T,-w.inv(a)@v@c@d),
            (d,vp@d,-w.inv(c)@u@a@b)]
    V = np.zeros((4,3,3,3),dtype=int)
    for part,(h,g,k) in zip(V,data):
        part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = h,g,k.T
    return w.mat(w.odd(V % p)).rank()


def jet(H,z):
    return [sum(a*i**d*pow(z,i-d,p) for i,a in enumerate(H) if i>=d)%p
            for d in range(2)]


def contact(src,dst,H,z):
    def recover(j,cols,v):
        X = np.stack([r[j].flatten() for r in dst.pairs])
        rows = columns(X[:,cols].T,3)
        return (v@w.inv(X[rows][:,cols])%p@X[rows]%p).reshape(2,2)
    U,R = jet(H,z)
    lam = next(n for n in range(p) if w.mat(U-n*I3).rank()==1)
    V,L = w.ker(U.T-lam*I3),w.ker(U-lam*I3)
    assert det(V.T@L)
    hits = []
    for t in range(p+1):
        a = V@np.array([1,t] if t<p else [0,1])%p
        b = L@np.array([[0,1],[-1,0]])@L.T@a%p
        if not a@R@b%p:
            c,d = recover(0,dst.i,a),recover(1,dst.j,w.inv(dst.G)@b%p)
            assert det(c) and det(d)
            pair = (c,d)
            args = src.pairs[0]+pair if src is flags.ab else pair+src.pairs[0]
            hits.append(odd_rank(*args,z))
    assert hits==[27,27],hits


def wedge(a,b):
    a,b = [(c-c[0,0]*I3).flatten()[1:]%p for c in [a,b]]
    t = np.outer(a,b)
    return (t-t.T).flatten()%p


def derivative(H,J,z):
    A,B = jet(H,z)
    C,D = jet(J,z)
    def tests(t):
        U,R = (A+t*C)%p,(B+t*D)%p
        S = (3*U-np.trace(U)*I3)%p
        return np.hstack([[np.trace(S@S),np.trace(S@R)],
                          wedge(R,U@U)+wedge(U,U@R+R@U)])%p
    vals = interpolate(list(range(4)),[tests(t) for t in range(4)])
    P,Q = map(polynomial,vals.T[:2])
    assert P.degree()==2 and Q.degree()<=2 and P.gcd(Q).degree()==0
    assert w.mat(vals[:,2:]).rank()==4


def ruling(H,J):
    def mul(A,B):
        return np.stack([sum(A[i]@B[j-i] for i in range(max(j-4,0),min(5,j+1)))
                         for j in range(9)])%p
    rows = np.zeros((9,6,3,3),dtype=int)
    rows[0,0],rows[:5,1],rows[:5,2] = I3,H,J
    rows[:,3],rows[:,4],rows[:,5] = mul(H,H),mul(H,J)+mul(J,H),mul(J,J)
    return minor_gcd(rows.reshape(9,6,9),6,finite=True)


def infinity(H,J):
    i = np.nonzero(H[4].flatten())[0][0]
    c = J[4].flatten()[i]*pow(int(H[4].flatten()[i]),-1,p)%p
    assert not np.any((J[4]-c*H[4])%p)
    U,L = H[4],(J[3]-c*H[3])%p
    assert w.mat(np.stack([I3,U,L,U@U,U@L+L@U,L@L]).reshape(6,9)).rank()==6


def verify(M):
    for src,dst,ms in [(flags.ab,flags.cd,M),(flags.cd,flags.ab,M.transpose(0,1,3,2))]:
        a,b = src.pairs[0]
        disc = sp.Poly(0,x,modulus=p)
        for m in ms:
            for n in (0,1):
                H = matrix_poly(np.stack([dst.decode(y[n]) for y in m]))
                f = H.charpoly()
                d = sp.Poly(sp.discriminant(f.as_expr(),f.gen),x,modulus=p)
                assert d.degree()==24
                disc = disc.gcd(d)
        assert disc==D0**2
        for point in [(a@b%p,b),(a,b@a%p)]:
            g = sp.Poly(0,x,modulus=p)
            for n,m in enumerate(ms):
                H = np.stack([dst.decode(y[0]) for y in m])
                J = np.stack([dst.decode(src.encode(*point)@y%p) for y in m])
                g = g.gcd(ruling(H,J))
                if not n:
                    infinity(H,J)
                    for z in roots:
                        derivative(H,J,z)
                        contact(src,dst,H,z)
            assert g==D0**3
    print("PASS: both projections, discriminants D^2, four ruling tests D^3,")
    print("rank six at infinity, four split exceptional scales, odd ranks 27.")


if __name__=='__main__':
    split()
    verify(radial.coefficients().reshape(5,2,8,8).transpose(1,0,2,3))
