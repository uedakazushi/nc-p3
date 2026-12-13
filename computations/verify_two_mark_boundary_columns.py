"""Two limiting columns and two regularity tests on the moving W family."""
from itertools import combinations
import numpy as np
import verify_two_mark_flags as f
import verify_two_mark_moving_flag as moving
from verify_two_mark_flags import ab, p, w, det, interpolate, polynomial, I3

rows = [[69,1,1,1],[69,1,1,0],[9,78,66,44],[44,86,9,70],
        [21,10,53,98],[74,77,72,79],[52,13,84,46],[51,38,19,93],[79,65,41,83]]


def gcd_minors(samples, n):
    degree = len(samples)-1
    g = polynomial([0])
    top = False
    for indices in combinations(range(samples[0].shape[1]),n):
        z = polynomial(interpolate(list(range(degree+1)),
                                   [det(A[:,indices]) for A in samples]))
        g = g.gcd(z)
        top |= z.degree()==degree
    assert top
    return g.monic()


def evaluate(M,x):
    return sum(pow(x,k,p)*z for k,z in enumerate(M)) % p


def six(M,x):
    H,J = [ab.decode(c) for c in evaluate(M,x).T[:2]]
    return np.stack([I3,H,J,H@H,H@J+J@H,J@J]).reshape(6,9) % p


def disc(z):
    h = ab.decode(z)
    a = int(np.trace(h))
    b = (a*a-int(np.trace(h@h)))//2
    c = det(h)
    return (a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c) % p


def columns(u=f.I,scaled=False):
    M = np.stack([moving.column(row,1 if j<2 else 3,u)
                  for j,row in enumerate(rows)],axis=2)
    U = np.array([[a*h,b*h,a*q,b*q,a*a*q*pow(b,-1,p)]
                  for a,b,q,h in rows]) % p
    assert det(U[:5])
    Q = M.reshape(32,9)
    K = w.ker(U.T).T
    scale = w.ker((Q[:,None,:]*K[None,:,:]).reshape(-1,9) % p)
    assert scale.shape==(9,1) and np.all(scale)
    N = (Q[:,:5]*scale[:5,0])@w.inv(U[:5].T) % p
    assert not np.any((N@U.T-Q*scale.T) % p)
    H = N[:,1].reshape(4,8)
    assert not np.any(H[3])
    J = (N[:,3].reshape(4,8)-8*H) % p
    J[1:] = (J[1:]+H[:3]) % p
    assert not np.any(J[2:])

    a = 2
    c = 3*(11*a*pow(5,-1,p)-a-1) % p
    g = (1-3*a*pow(5,-1,p)) % p
    D = (N@np.array([a*c,c,a,1,a*a])).reshape(4,8) % p
    Z = (N@np.array([a,1,0,0,0])).reshape(4,8) % p
    assert not np.any(Z[3])
    D[1:] = (D[1:]+g*Z[:3]) % p
    assert not np.any(D[3])
    L = np.concatenate([M[:,:,:2],H[:,:,None],J[:,:,None],D[:,:,None]],axis=2)
    if scaled:
        L[:,:,:2] = L[:,:,:2]*scale[:2,0] % p
        return L
    return M,gcd_minors([evaluate(L,x).T for x in range(8)],5)


def verify():
    old = f.W,moving.R
    try:
        M,b = columns()
        g = [polynomial(interpolate(list(range(7)),[disc(evaluate(M,t)[:,j])
                                                    for t in range(7)])) for j in range(2)]
        assert all(z.degree()==6 for z in g)
        assert g[0].gcd(g[1]).degree()==4
        d = gcd_minors([six(M,t) for t in range(9)],6)
        moving.R = (f.I+old[0])@old[1] % p
        assert det(moving.R)
        M,c = columns()
        assert b.degree()==c.degree()==2 and b.gcd(c).degree()==0
        print("PASS: reconstructed five coordinates, coprime quadratic gcds of septics.")
        e = gcd_minors([six(M,t) for t in range(9)],6)
        h = polynomial(interpolate(list(range(7)),[disc(evaluate(M,t)[:,0]) for t in range(7)]))
        assert g[0].gcd(g[1]).gcd(h).degree()==0
        assert d.degree()==e.degree()==6 and d.gcd(e).degree()==0
        print("PASS: coprime discriminants and coprime sextic gcds of octics.")
    finally:
        f.W,moving.R = old


if __name__=="__main__":
    verify()
