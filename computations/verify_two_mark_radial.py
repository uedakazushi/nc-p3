"""Certificates on the entire common scaling line of the four products."""
import numpy as np
import sympy as sp
import verify_two_mark_flags as flags
from verify_two_mark_flags import (E,W,I3,ab,cd,p,w,x,inputs,interpolate,det,
                                   value,pairing,polynomial,matrix_poly)
from flint import nmod_poly

samples = [(51,6),(61,21),(42,30),(93,91),(64,27),(9,81),(10,31),
           (99,88),(41,60),(10,82),(55,16),(64,96),(9,72)]
exception = sp.Poly((1-8*x+15*x**2)*(1-11*x+15*x**2),x,modulus=p).monic()


def coefficients():
    data = []
    for i,j in samples:
        scale = pairing(i,j).flatten()
        u,r = inputs(i,j)
        vals = []
        try:
            for z in range(17):
                flags.E,flags.W = E*z % p,W*z % p
                vals.append([value(*a,*b,u,r) for a in ab.pairs for b in cd.pairs])
        finally:
            flags.E,flags.W = E,W
        F = interpolate(list(range(17)),vals)
        rows = []
        for k,s in enumerate(scale):
            assert s
            f = nmod_poly(F[:,k].tolist(),p)
            g = nmod_poly([1],p)
            for q,e in f.factor()[1]:
                assert e%4==0
                g *= q**(e//4)
            g *= int(s)*pow(int(g(1)),-1,p) % p
            assert f*pow(int(s),4,p)==g**4*int(f(1))
            rows.append([int(g[t]) for t in range(5)])
        data.append(rows)
    return np.array(data).transpose(2,0,1)


def gradient(H):
    return np.stack([np.hstack([(4-i)*H[i],(i+1)*H[i+1]]) for i in range(4)]) % p


def minor_gcd(H,n,finite=False):
    rng = np.random.default_rng(7)
    g = sp.Poly(0,x,modulus=p)
    deg = (len(H)-1)*n
    top = False
    ts = list(range(deg+1))
    for _ in range(25):
        i = rng.choice(H.shape[1],n,replace=False)
        j = rng.choice(H.shape[2],n,replace=False)
        a = H[:,i,:][:,:,j]
        vals = [det(sum(pow(t,l,p)*h for l,h in enumerate(a))) for t in ts]
        f = polynomial(interpolate(ts,vals))
        top |= f.degree()==deg
        g = g.gcd(f)
    assert top or finite
    return g


def reference():
    # Normalize all 13 rows with the same fourth root at z=1.
    ts = list(range(17))
    table = []
    for i in ts:
        vals = []
        for j in ts:
            u,r = inputs(i,j)
            assert det(u@r)
            vals.append(value(*ab.pairs[0],*cd.pairs[0],u,r)*pow(det(u@r),8,p) % p)
        table.append(vals)
    P = interpolate(ts,interpolate(ts,table).T).T % p
    assert P[0,0]
    P = P*pow(int(P[0,0]),-1,p) % p
    root = np.zeros((5,5),dtype=int)
    root[0,0] = 1
    def square(Z):
        n = len(Z)
        v = np.zeros((2*n-1,2*n-1),dtype=int)
        for i in range(n):
            for j in range(n):
                v[i:i+n,j:j+n] += Z[i,j]*Z
        return v % p
    for i,j in sorted(np.ndindex(5,5),key=sum)[1:]:
        root[i,j] = (P[i,j]-square(square(root))[i,j])*pow(4,-1,p) % p
    assert np.array_equal(square(square(root)),P)
    return root.flatten()


def corners(H):
    # Reconstruct the bidegree (4,4) forms from the thirteen evaluations.
    U,V = np.array([1,8,15]),np.array([1,11,15])
    basis = [np.outer(np.convolve(U,a),np.convolve(V,b)) for a in I3 for b in I3]
    for a in np.eye(5,dtype=int)[:2]:
        basis.extend([np.outer(a,np.convolve(V,V)),np.outer(np.convolve(U,U),a)])
    S = np.stack(basis).reshape(13,25) % p
    X = np.array([[pow(i,k,p)*pow(j,h,p) % p for k in range(5) for h in range(5)]
                  for i,j in samples])
    scales = np.diag(X@reference() % p)
    assert det(scales)
    C = S.T@w.inv(X@S.T) % p@scales % p
    shapes = np.stack([(C@h % p).reshape(5,5,64) for h in H])
    from math import comb
    from flint import fq_default_ctx, fq_default_poly_ctx
    F = fq_default_ctx(101,2,"a")
    R = fq_default_poly_ctx(F)
    t = R.gen()
    b = next(v for i in range(101) for j in range(101)
             if (v:=F(i)+F.gen()*j)**2+11*v+15==0)
    for u in [F(20),F(67)]:
        for v in [1/b,1/(-11-b)]:
            assert 1+8*u+15*u**2==0 and 1+11*v+15*v**2==0
            def jet(k,l,d):
                return [sum((int(shapes[d,i,j,n]*comb(i,k)*comb(j,l))*u**(i-k)*v**(j-l)
                             for i in range(k,5) for j in range(l,5)),F(0))
                        for n in range(64)]
            pivots = []
            def reduce_vector(a):
                for j,row in pivots:
                    a = [x-y*a[j] for x,y in zip(a,row)]
                return a
            for a in [jet(0,2,1),jet(2,0,1)]:
                h = reduce_vector(a)
                j = next(j for j,e in enumerate(h) if e!=0)
                pivots.append((j,[e/h[j] for e in h]))
            g = R([0])
            top = False
            for c in zip(*(reduce_vector(jet(1,1,d)) for d in range(5))):
                f,r = divmod(R(list(c)),(t+u)*(t+v))
                assert r.is_zero()
                g = g.gcd(f)
                top |= f.degree()==2
            assert top and g.degree()==0
    print("PASS: mixed jets at all four corners over F101^2.")


def check(H):
    corners(H)
    assert minor_gcd(gradient(H),13)==exception
    assert minor_gcd(gradient(H),12).degree()==0
    M = H[:,0].reshape(5,8,8)
    assert minor_gcd(gradient(M),4).degree()==0
    assert minor_gcd(M,4,finite=True).gcd(exception).degree()==0
    for target,h in [(cd,M),(ab,M.transpose(0,2,1))]:
        V = matrix_poly(np.stack([target.decode(z[0]) for z in h]))
        D = sp.Poly(3*sp.trace(V*V)-sp.trace(V)**2,x,modulus=p)
        assert D.gcd(exception).degree()==0
        U = sp.Matrix.vstack(sp.eye(3).reshape(1,9),V.reshape(1,9),(V*V).reshape(1,9))
        g = sp.Poly(0,x,modulus=p)
        top = False
        for i in [(0,1,2),(0,1,3),(0,2,5),(0,4,7),(0,1,5)]:
            f = sp.Poly(U[:,list(i)].det(method="domain-ge"),x,modulus=p)
            top |= f.degree()==12
            g = g.gcd(f)
        assert top and g==exception and g.gcd(g.diff()).degree()==0
    print("PASS: radial derivatives, squarefree nonregular tests and rank bounds.")


if __name__=="__main__":
    assert flags.w.mat(np.stack([pairing(i,j).flatten() for i,j in samples])).rank()==13
    check(coefficients())
