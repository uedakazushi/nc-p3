"""Full commutator fibers on the four exceptional spectral types."""
import numpy as np
from verify_two_mark_proportional import I,p,w

N = np.array([[0,1],[0,0]])


def commutator_pair(K):
    T = (w.inv(K)-I) % p
    C = np.array([[95,63],[69,90]])
    i,j = np.argwhere(T)[0]
    C[j,i] = (C[j,i]-np.trace(T@C)*pow(int(T[i,j]),-1,p)) % p
    D = intertwiner(w.inv(K)@C % p, C, np.array([[58,78],[84,22]]))
    assert not np.any((C@D-K@D@C) % p)
    return C,D


def intertwiner(P,Q,Z):
    r = (P@Z+Z@Q-np.trace(P)*Z) % p
    assert not np.any((P@r-r@Q) % p) and w.mat(r).det()
    return r


def certificate(E,W,Y,parameter=None):
    K,L = w.inv(E)@W % p,w.inv(E)@Y % p
    A,B = commutator_pair(L)
    C,D = commutator_pair(K)
    r = intertwiner(W,Y.T,np.array([[13,35],[62,91]]))
    u = I
    if parameter is not None:
        u = np.diag([0,1])
        r = (I+parameter*W)@r % p
    up = r@w.inv(B@A).T % p
    v = (I-E) % p
    vp = w.inv(up)@(I-W) % p
    data = [(A,u@A,(up@A.T).T), (C,v@C,-w.inv(D)@up@A.T@B.T),
            (B,(-w.inv(A.T)@vp@D@C).T,-w.inv(A)@v@C@D),
            (D,vp@D,-w.inv(C)@u@A@B)]
    V = np.zeros((4,3,3,3), dtype=int)
    for part,(a,g,h) in zip(V,data):
        part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = a,g,h.T
    return int(w.mat(w.odd(V % p)).det())


def verify():
    w.p = p
    U = np.diag([3,5])
    V = 3*I+N
    T = np.diag([1,5])
    examples = [
        (I+N, I+2*N.T, I+5*N.T),
        (U, U+N, U+N.T),
        (T, np.array([[2,1],[3,4]]), T+N),
        (V, 3*I+2*N, 3*I+N.T),
        (V, 3*I+N.T, 3*I+2*N),
    ]
    values = [certificate(*z) for z in examples]
    assert values == [100,70,23,49,82]
    W = np.array([[1,2],[1,7]])
    Y = np.array([[3,2],[5,5]])
    n = 0
    for x in range(19):
        d = int(w.mat(I+x*W).det())
        if not d:
            continue
        val = certificate(T,W,Y,x)
        assert val*d**8 % p == 19*((x+6)*(x+18)*(x*x+18*x+40))**4 % p
        n += 1
    assert n >= 17
    assert all(s % p for s in [18**2-160, 6**2-18*6+40, 18**2-18*18+40])
    print("PASS: separated quartic with two singular factors.")
    print("PASS: odd determinants over F101:",values)


if __name__ == "__main__":
    verify()
