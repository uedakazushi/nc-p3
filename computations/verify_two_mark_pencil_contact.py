"""Residual discriminants and positive dimensional contact fibers on one pencil."""
from itertools import combinations
import numpy as np
from verify_two_mark_contact import (ab,cd,E,I,I3,p,w,det,polynomial,interpolate,
                                     discriminant,reconstruction,limiting_matrix)
from verify_two_mark_flags import pencil,R,W

d = polynomial([1,8,15])
roots = polynomial([16*26,-42,1])


def minor_gcd(rows,n):
    vals = [[det(A[:,list(c)]) for c in combinations(range(9),n) if 0 in c]
            for A in rows]
    g = polynomial([0])
    top = False
    for v in interpolate(list(range(len(rows))),vals).T:
        F = polynomial(v)
        top |= F.degree()==len(rows)-1
        g = g.gcd(F)
    assert top
    return g.monic()


def recover(j,cols,v):
    X = np.stack([r[j].flatten() for r in cd.pairs])
    rows = next(list(c) for c in combinations(range(8),3) if det(X[list(c)][:,cols]))
    return (v@w.inv(X[rows][:,cols]) % p@X[rows] % p).reshape(2,2)


def verify():
    T = pencil(True)
    def matrix(t):
        return sum(pow(t,k,p)*h for k,h in enumerate(T)) % p
    ts = list(range(25))
    F = [polynomial(interpolate(ts,[discriminant(cd.decode(matrix(t)[n]))
                                     for t in ts])) for n in (0,2)]
    assert max(f.degree() for f in F)==24
    assert F[0].gcd(F[1]).monic()==(d**6*roots**2).monic()
    a,b = ab.pairs[0]
    for t in (16,26):
        C,D = reconstruction(cd.decode(matrix(t)[0]))
        assert w.mat(limiting_matrix(a,b,C,D,(I+t*E)%p)).rank()==42
    print("PASS: residual discriminant gcd of degree four, both limiting ranks 42.")

    for n,values in [(0,[8,51]),(2,[68,92])]:
        a,b = ab.pairs[n]
        point = (a@b,b) if n==0 else (a,b@a)
        co = ab.encode(*point)
        def generators(t):
            M = matrix(t)
            return cd.decode(M[n]),cd.decode(co@M % p)
        rows = []
        for t in range(33):
            H,J = generators(t)
            rows.append(np.stack([I3,H,J,H@H,H@J+J@H,J@J]).reshape(6,9))
        assert minor_gcd(rows,6)==(d**7*roots**3).monic()
        for t,h in zip((16,26),values):
            H,J = generators(t)
            Z = [(H+x*J) % p for x in range(4)]
            rows = [np.stack([I3,m,m@m]).reshape(3,9) for m in Z]
            assert minor_gcd(rows,3)==polynomial([-h,1])**2
            A,B = (a@(I+h*b)%p,b) if n==0 else (a,b@(I+h*a)%p)
            assert det(A@B)
            m = (H+h*J) % p
            N = next(m-x*I3 for x in range(p) if w.mat(m-x*I3).rank()==1)
            x,y = w.ker(N.T),w.ker(N)
            assert det(x.T@y)
            y = y@w.inv(x.T@y) % p
            C = recover(0,cd.i,x[:,0])
            D = recover(1,cd.j,w.inv(cd.G)@y[:,1] % p)
            assert not np.any((E@C@D-W@D@C) % p)
            assert det(C@D) and w.mat(limiting_matrix(A,B,C,D,(I+t*E)%p)).rank()==44
        print("PASS: ruling",n,"residual gcd degree six, two irreducible contacts of generic nullity at most 4.")


if __name__=='__main__':
    verify()
