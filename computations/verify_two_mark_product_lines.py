"""Multiplicity tests on exceptional product pairs, in characteristic 101."""
import numpy as np
from sympy import Poly, symbols
from verify_two_mark_fixed_products import I, N, commutator_pair, intertwiner, p, w


def matrix(t,d,a,b=1):
    return np.array([[a,b],[(a*(t-a)-d)*pow(b,-1,p) % p,t-a]]) % p


def det(M):
    return int(w.mat(M % p).det())


def pencil(E,W,Y,move_first=False,remove=False):
    assert det(E)==det(W)==det(Y) and np.trace(W-Y) % p == 0
    A,B = commutator_pair(w.inv(E)@Y % p)
    C,D = commutator_pair(w.inv(E)@W % p)
    r0 = intertwiner(W,Y.T,np.array([[13,35],[62,91]]))
    values = []
    for t in range(19):
        u,r = ((I+t*E,r0) if move_first else (I+3*E,(I+t*W)@r0))
        u,r = u % p,r % p
        d = det(u@r)
        if not d:
            continue
        up = r@w.inv(B@A).T % p
        v = w.inv(u)@(I-E) % p
        vp = w.inv(up)@(I-W) % p
        data = [(A,u@A,(up@A.T).T), (C,v@C,-w.inv(D)@up@A.T@B.T),
                (B,(-w.inv(A.T)@vp@D@C).T,-w.inv(A)@v@C@D),
                (D,vp@D,-w.inv(C)@u@A@B)]
        V = np.zeros((4,3,3,3),dtype=int)
        for part,(a,g,h) in zip(V,data):
            part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = a,g,h.T
        values.append((t,det(w.odd(V % p))*d**8 % p))
    assert len(values)>=17
    z = symbols("x")
    H = np.array([[pow(t,j,p) for j in range(17)] for t,_ in values[:17]])
    coeff = w.inv(H)@np.array([v for _,v in values[:17]]) % p
    P = Poly(sum(int(a)*z**j for j,a in enumerate(coeff)),z,modulus=p)
    assert P.degree()==16
    if remove:
        assert det(W-I)==0 and np.trace(W)%p!=2 and not move_first
        P = P.exquo(Poly((z+1)**8,z,modulus=p))
    assert all(e==4 for _,e in P.sqf_list()[1])
    print(P.LC(), P.sqf_part().as_expr())


if __name__=="__main__":
    w.p = p
    U = np.diag([3,5])
    V = 3*I+N
    H = matrix(8,15,2)
    for example in [
        (U,U+N,H), (U,H,U+N),
        (V,3*I+N.T,3*I+5*N.T),
        (np.diag([1,5]),matrix(6,5,3),matrix(6,5,2,3),False,True),
        (I+N,matrix(7,1,1),matrix(7,1,4)),
        (V,matrix(-6,9,1),matrix(-6,9,4)),
        (V,matrix(10,9,2),matrix(10,9,4),True),
        (3*I,matrix(7,9,1),matrix(7,9,4))
    ]:
        pencil(*example)
    print("PASS: eight pencils without a fifth-order zero after indicated removal.")
