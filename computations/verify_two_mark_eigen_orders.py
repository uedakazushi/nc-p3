"""Fixed intertwiner obstruction via two eigenvalue orders over F101."""
import numpy as np
from verify_two_mark_boundary_columns import f, moving, w, p, det, interpolate, polynomial, evaluate

samples = (((1,2,3,4,5),(1,2,4,5,6)), ((1,2,3,4,5),(1,3,4,5,6)))


def fourth_root(ts,ys):
    F = polynomial(interpolate(ts,ys))
    root = F.sqf_part().monic()
    assert root.degree()==4 and root**4==F.monic()
    return root


def compute(order,h,W,R):
    a,b = map(int,np.diag(f.E))
    row = (b*pow(a,-1,p) % p,1,1,h)
    moving.R = R
    C,D,f.W,_ = moving.data(2,row)
    assert det(C@D)
    pair = moving.ab.pairs[0]
    ts = list(range(1,18))
    base = fourth_root(ts,[f.value(*pair,C,D,np.diag([j,1]),R)*pow(j,8,p) % p
                           for j in ts])
    inputs = samples[order][1-h]
    vals = []
    for j in inputs:
        u = np.diag([j,1])
        f.W = W
        ts = list(range(17))
        values = []
        for t in ts:
            G = (f.I+t*W) % p
            assert det(G)
            values.append(f.value(*pair,C,D,u,G@R % p)*pow(det(G),8,p) % p)
        root = fourth_root(ts,values)
        assert root.eval(0) and base.eval(j)
        grid = [0,1,2,4,5] if order and h and j==3 else list(range(5))
        z = []
        for t in grid:
            moving.R = (f.I+t*W)@R % p
            Q = moving.column(row,1,u)
            assert not np.any(Q[2:])
            v = int(evaluate(Q,2)[0])
            assert root.eval(t) and v
            z.append(Q[:2]*int(root.eval(t))*pow(v,-1,p) % p)
        L = interpolate(grid,np.array(z).reshape(5,-1))
        vals.append(L*int(base.eval(j))*pow(int(root.eval(0)),-1,p) % p)
    S = interpolate(inputs,np.array(vals).reshape(5,-1)).reshape(5,5,2,8)
    assert not np.any(S[0]) and not np.any(S[1,:,1])
    return S


def verify():
    E,Y,W,R,ab = f.E,f.Y,f.W,moving.R,moving.ab
    try:
        for order in range(2):
            J = f.I[::-1] if order else f.I
            f.E,f.Y = J@E@J,J@Y@J
            moving.ab = f.Flags(J@f.A@J,J@f.B@J)
            S = np.stack([compute(order,h,W,R@J) for h in (1,0)],axis=4)
            M = np.concatenate([np.pad(S[1:,:,:,:,k],[(0,0),(0,0),(l,1-l),(0,0)])
                                for k in range(2) for l in range(2)],axis=3)
            Z = np.concatenate([M[0,:3,:2].reshape(6,32),M[1].reshape(15,32),
                                M[2,:3].reshape(9,32),M[3,:1].reshape(3,32)])
            K = w.ker(Z.T)
            assert K.shape==(33,1)
            Q = K[6:21].reshape(5,3)
            Q = Q*pow(int(Q[4,2]),-1,p) % p
            assert not np.any(Q[:,:2])
            assert Q[:,2].tolist()==([24,16,78,52,1] if order else [78,4,52,70,1])
            print("PASS: order",order,"rank 32, quadratic block",Q[:,2].tolist())
        assert (4*24-16*78) % p
    finally:
        f.E,f.Y,f.W,moving.R,moving.ab = E,Y,W,R,ab


if __name__=="__main__":
    verify()
