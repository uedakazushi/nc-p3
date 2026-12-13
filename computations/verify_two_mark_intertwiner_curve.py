"""Simultaneous tests at two u values, with x fixed and r arbitrary."""
from itertools import combinations
import numpy as np
from verify_two_mark_boundary_columns import (
    columns, evaluate, f, moving, ab, p, w, rows, I3, det, interpolate, polynomial)

degrees = [1,1,2,1,2]


def tensor(u):
    W,R = f.W,moving.R
    try:
        C,D,f.W,_ = moving.data(2,rows[0])
        ts = list(range(17))
        vals = []
        for t in ts:
            G = (f.I+t*W) % p
            assert det(G)
            vals.append(f.value(*ab.pairs[0],C,D,u,G@R % p)*pow(det(G),8,p) % p)
        F = polynomial(interpolate(ts,vals))
        root = F.sqf_part().monic()
        assert root.degree()==4 and root**4==F.monic()
        Z = []
        for t in range(5):
            moving.R = (f.I+t*W)@R % p
            L = columns(u,scaled=True)
            v = int(evaluate(L,2)[0,0])
            assert root.eval(t)
            Z.append(L*int(root.eval(t))*pow(v,-1,p) % p)
        T = interpolate(ts[:5],np.array(Z).reshape(5,-1)).reshape(5,4,8,5)
        for j,n in enumerate(degrees):
            assert not np.any(T[:,n+1:,:,j])
        return T
    finally:
        f.W,moving.R = W,R


def coefficients(fun,a,b):
    vals = np.array([[fun(x,t) for x in range(a+1)] for t in range(b+1)])
    V = interpolate(list(range(b+1)),vals.reshape(b+1,-1))
    V = V.reshape(b+1,a+1,-1).transpose(1,0,2)
    U = interpolate(list(range(a+1)),V.reshape(a+1,-1))
    return U.reshape(a+1,b+1,-1)


def discriminant_factor(t):
    return (1+11*t+15*t*t) % p


def regular(T):
    def wed(H):
        A = np.stack([I3,H,H@H]).reshape(3,9)
        return [det(A[:,j]) for j in combinations(range(9),3) if 0 in j]
    def values(x,t):
        M = evaluate(evaluate(T,t),x)[:,:2]
        points = [*M.T,M.sum(axis=1),M[:,0]-M[:,1]]
        V = np.array([wed(ab.decode(v)) for v in points])
        return V.flatten()*pow(discriminant_factor(t),-2,p) % p
    A = coefficients(values,3,8)
    assert w.mat(A.reshape(36,-1)).rank()==36
    print("PASS: regularity tests span all 36 forms.")


def minors(T,sets,a,b):
    matrices = []
    for cols in sets:
        n = len(cols)
        k = sum(degrees[i] for i in cols)
        def values(x,t):
            M = evaluate(evaluate(T,t),x)[:,cols]
            V = np.array([det(M[list(j)]) for j in combinations(range(8),n)])
            return V*pow(discriminant_factor(t),1-n,p) % p
        A = coefficients(values,k,b)
        for j in range(a-k+1):
            matrices.append(np.pad(A,[(j,a-k-j),(0,0),(0,0)]))
    V = np.concatenate(matrices,axis=2).reshape((a+1)*(b+1),-1)
    L = w.ker(V.T)
    # Forms h(x) such that h(x) times every binary form of degree b lies in V.
    return V.shape[0]-L.shape[1],w.ker(L.reshape(a+1,-1).T)


def verify():
    P = [tensor(np.diag([j,1])) for j in (1,2)]
    regular(P[0])
    for sets,a,b,rank in [([(0,1),(2,3)],3,6,27),
                          (list(combinations(range(5),3)),5,8,52)]:
        values = [minors(T,sets,a,b) for T in P]
        assert all(r==rank for r,K in values)
        assert w.mat(np.concatenate([K for r,K in values],axis=1)).rank()==a+1
        print("PASS: ranks",rank,"and combined binary span",a+1)


if __name__=="__main__":
    verify()
