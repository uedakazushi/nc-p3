"""Two flag rulings, limiting odd system and all invertible pencil pairs."""
from itertools import combinations, product
import numpy as np
from verify_two_mark_flags import (I,I3,E,W,R,ab,cd,w,p,columns,det,interpolate,
                                   polynomial,pairing)
from verify_two_mark_radial import samples,reference


def tensor():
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
    H = np.stack([pairing(i,j).flatten() for i,j in samples])
    return (C@H % p).reshape(5,5,8,8)


def all_pencils(T):
    ts = [x for x in range(p) if (1+8*x+15*x*x)*(1+11*x+15*x*x)%p][:19]
    X = np.array([[pow(t,k,p) for k in range(5)] for t in ts])
    B = np.einsum('ti,sj,ijab->tsab',X,X,T).reshape(-1,8,8) % p
    i,j = np.array(list(combinations(range(8),2))).T
    minors = B[:,i[:,None],i]*B[:,j[:,None],j]-B[:,i[:,None],j]*B[:,j[:,None],i]
    assert w.mat(minors.reshape(len(B),-1)).rank()==37

    def reduce(h):
        return ((h-h[:,0,0,None,None]*I3).reshape(-1,9)[:,1:]) % p
    for src,dst,M in [(ab,cd,B),(cd,ab,B.transpose(0,2,1))]:
        eq = []
        for z in range(36):
            a,b = src.pairs[z%8]
            Y = M[:,z%8]
            h = src.encode(a@b,b) if z<16 else src.encode(a,b@a)
            Y1 = h@M % p
            l = z//8
            Y = (Y1[:,l,None]*Y-Y[:,l,None]*Y1) % p
            H = np.stack([dst.decode(h) for h in Y])
            A,D = reduce(H),reduce(H@H)
            eq.append((A[:,i]*D[:,j]-A[:,j]*D[:,i]) % p)
        assert w.mat(np.hstack(eq)).rank()==277
    print('PASS: quadratic minors span 37, normalized regularity tests 277 both ways.')


def limiting_matrix(A,B,C,D,u=I,inputs=None):
    if inputs is None:
        E0,W0,R0,V=E,W,R,w.inv(u)@(I-E) % p
    else:
        E0,W0,R0,V=inputs
    up = R0@w.inv(B@A).T % p
    v = V
    vp = w.inv(up)@(I-W0) % p
    Kinv = w.inv(W0)@E0 % p
    ht,g = up@A.T % p,u@A % p
    k,m = -up@A.T@B.T % p,-g@B % p
    ft,i = -w.inv(A.T)@vp % p@Kinv % p,-w.inv(A)@v % p
    vec = np.eye(48,dtype=int).reshape(48,6,2,2,2)
    X,Y,Z,T,Q,P = vec.transpose(1,0,2,3,4)
    L = [Q@D-D@Y,P@C-C@T,(Q-Y).trace(axis1=2,axis2=3),(P-T).trace(axis1=2,axis2=3)]
    L.append((A@Z-Z@A).transpose(0,2,1,3)+(v@P).transpose(0,2,3,1)
             -(vp@Q@Kinv).transpose(0,1,3,2))
    L.append((P-T@Kinv).transpose(0,2,3,1)+(g@Z).transpose(0,2,1,3)-ft.T@X)
    L.append((X@B-B@X)+(Y@m).transpose(0,2,1,3)-(T@k).transpose(0,2,3,1))
    L.append((Y-Q@Kinv).transpose(0,2,1,3)+X@i-(Z@ht.T).transpose(0,3,2,1))
    return np.hstack([l.reshape(48,-1) for l in L]).T % p


def reconstruction(H):
    # A double eigenvalue in F101, distinct from the third one.
    a = next(n for n in range(p) if not det(H-n*I3)
             and (np.trace(H)-3*n)%p and
             (np.trace(H-n*I3)**2-np.trace((H-n*I3)@(H-n*I3)))%p==0)
    x,y = w.ker(H.T-a*I3),w.ker(H-a*I3)
    assert x.shape==y.shape==(3,1) and not (x.T@y)[0,0]%p
    def recover(j,cols,v):
        X = np.stack([r[j].flatten() for r in cd.pairs])
        rows = columns(X[:,cols].T,3)
        return (v@w.inv(X[rows][:,cols]) % p@X[rows] % p).reshape(2,2)
    return recover(0,cd.i,x[:,0]),recover(1,cd.j,w.inv(cd.G)@y[:,0] % p)


def discriminant(H):
    A = (3*H-np.trace(H)*I3) % p
    return (int(np.trace(A@A))**3-54*det(A)**2) % p


def ruling(M,first,n,roots):
    a,b = ab.pairs[n]
    point = (a@b,b) if first else (a,b@a)
    H,J = cd.decode(M[n]),cd.decode(ab.encode(*point)@M % p)
    assert w.mat(np.stack([I3,H,J,H@H,H@J+J@H,J@J]).reshape(6,9)).rank()==6
    ts = list(range(7))
    F = polynomial(interpolate(ts,[discriminant(H+s*J) for s in ts]))
    assert F.degree()==6
    G = F.gcd(F.diff())
    assert G.degree()==2 and all(not G.eval(x) for x in roots)
    for x in roots:
        A,B = (a@(I+x*b) % p,b) if first else (a,b@(I+x*a) % p)
        C,D = reconstruction((H+x*J) % p)
        assert det(A@B) and not det(C) and not det(D)
        assert not np.any((E@C@D-W@D@C) % p)
        assert w.mat(limiting_matrix(A,B,C,D)).rank()==42
    print('PASS: simple pencil of regular slices, repeated roots',roots,'nullities 6.')


def nilpotent_lines(M):
    points = np.array([a for a in product(range(5),repeat=3) if sum(a)==4])
    for axis in (0,1):
        rows = []
        for x in points:
            S = np.stack([np.outer(x,y) if axis==0 else np.outer(y,x)
                          for y in np.cross(x,I3)])
            co = S.reshape(3,9)[:,ab.cols]@ab.inverse % p
            H = np.stack([cd.decode(h) for h in co@M % p])
            H = (3*H-H.trace(axis1=1,axis2=2)[:,None,None]*I3) % p
            J = H[:,None]@H[None,:] % p
            rows.append((J+J.transpose(1,0,2,3)).flatten())
        assert w.mat(np.stack(rows)).rank()==15
    print('PASS: nilpotent line quartics span 15 both ways.')


if __name__=='__main__':
    T = tensor()
    M = T[0,0]
    assert np.array_equal(M,pairing(0,0)) and det(M)
    ruling(M,True,0,[89,8])
    ruling(M,False,2,[96,20])
    nilpotent_lines(M)
    all_pencils(T)
