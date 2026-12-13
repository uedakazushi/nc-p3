"""Exact flag contact tests on a liftable product tuple over F101."""
from itertools import combinations
import numpy as np
import sympy as sp
from verify_two_mark_fixed_products import I, p, w, commutator_pair, intertwiner

w.p = p
E = np.diag([3,5])
W = np.array([[2,1],[3,9]])
Y = np.array([[5,1],[15,6]])
A,B = commutator_pair(w.inv(E)@Y % p)
C,D = commutator_pair(w.inv(E)@W % p)
R = intertwiner(W,Y.T,np.array([[13,35],[62,91]]))
I3 = np.eye(3,dtype=int)
x = sp.Symbol("x")
steps = [(0,1,92),(0,0,57),(2,1,86),(3,0,34),(4,1,79),(1,0,99),(5,0,25)]


def det(a):
    return int(w.mat(a).det())


def value(a,b,c,d,u,r):
    up = r@w.inv(b@a).T % p
    v = w.inv(u)@(I-E) % p
    vp = w.inv(up)@(I-W) % p
    data = [(a,u@a,(up@a.T).T),(c,v@c,-w.inv(d)@up@a.T@b.T),
            (b,(-w.inv(a.T)@vp@d@c).T,-w.inv(a)@v@c@d),
            (d,vp@d,-w.inv(c)@u@a@b)]
    V = np.zeros((4,3,3,3),dtype=int)
    for part,(h,g,k) in zip(V,data):
        part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = h,g,k.T
    return det(w.odd(V % p))*pow(det(a@b % p@c % p@d),-2,p) % p


def columns(z,n):
    return list(next(i for i in combinations(range(z.shape[1]),n)
                     if w.mat(z[:,i]).rank()==n))


class Flags:
    def __init__(self,a,b):
        self.pairs = [(a,b)]
        self.lines = []
        for parent,j,t in steps:
            y = self.pairs[parent]
            points = []
            for q in range(1,5):
                z = list(y)
                z[j] = y[j]@(I+q*t*y[1-j]) % p
                assert det(z[j])
                points.append(z)
            self.pairs.append(points[0])
            self.lines.append((parent,points))
        X,Z = [np.stack([z[i].flatten() for z in self.pairs]) for i in range(2)]
        self.i,self.j = columns(X,3),columns(Z,3)
        v = np.stack([np.outer(a[self.i],b[self.j]).flatten() for a,b in zip(X,Z)])
        self.G = w.ker(v).reshape(3,3)
        assert det(self.G)
        v = np.stack([self.coord(*z) for z in self.pairs])
        self.cols = columns(v,8)
        self.inverse = w.inv(v[:,self.cols])

    def coord(self,a,b):
        return np.outer(a.flatten()[self.i],self.G@b.flatten()[self.j] % p).flatten() % p

    def encode(self,a,b):
        return self.coord(a,b)[self.cols]@self.inverse % p

    def decode(self,y):
        H = np.zeros(9,dtype=int)
        H[self.cols] = self.inverse@y % p
        return H.reshape(3,3)

    def ratios(self,fun):
        h = fun(*self.pairs[0])
        z = [1]
        for parent,points in self.lines:
            f = [h*z[parent]**4 % p]+[fun(*v) for v in points]
            r = sum(a*b for a,b in zip([-25,48,-36,16,-3],f))*pow(48*f[0],-1,p) % p
            assert all(y==f[0]*(1+j*r)**4 % p for j,y in enumerate(f))
            z.append(z[parent]*(1+r) % p)
        return np.array(z)


ab,cd = Flags(A,B),Flags(C,D)


def inputs(i,j):
    return (I+i*E) % p,(I+j*W)@R % p


def pairing(i,j):
    u,r = inputs(i,j)
    first = ab.ratios(lambda a,b:value(a,b,C,D,u,r))
    return np.stack([k*cd.ratios(lambda c,d:value(a,b,c,d,u,r)) % p
                     for (a,b),k in zip(ab.pairs,first)])


def regular(m):
    assert det(m)==12
    for source,target,h,expected in [(ab,cd,m,49),(cd,ab,m.T,74)]:
        a,b = source.pairs[0]
        H = target.decode(h[0])
        assert int(sp.discriminant(sp.Matrix(H.tolist()).charpoly().as_expr())) % p==expected
        for point in [(a@b % p,b),(a,b@a % p)]:
            J = target.decode(source.encode(*point)@h % p)
            rows = [I3,H,J,H@H,H@J+J@H,J@J]
            assert w.mat(np.stack(rows).reshape(6,9)).rank()==6
    print("PASS: invertible pairing, discriminants 49 and 74, four ranks six.")


def span():
    pairs = [(51,6),(61,21),(42,30),(93,91),(64,27),(9,81),(10,31),
             (99,88),(41,60),(10,82),(55,16),(64,96),(9,72)]
    assert w.mat(np.stack([pairing(i,j).flatten() for i,j in pairs])).rank()==13
    print("PASS: thirteen independent evaluations.")


def interpolate(ts,values):
    mat = np.array([[pow(i,k,p) for k in range(len(ts))] for i in ts])
    return w.inv(mat)@np.array(values) % p


def polynomial(coeff):
    return sp.Poly(sum(int(c)*x**k for k,c in enumerate(coeff)),x,modulus=p)


def matrix_poly(co):
    return sp.Matrix([[polynomial(co[:,i,j]).as_expr() for j in range(co.shape[2])]
                      for i in range(co.shape[1])])


def pencil(first):
    def ij(t):
        return (t,0) if first else (0,t)
    ts,ys = [],[]
    for t in range(19):
        u,r = inputs(*ij(t))
        d = det(u@r)
        if d:
            ts.append(t)
            ys.append(value(A,B,C,D,u,r)*d**8 % p)
        if len(ts)==17:
            break
    assert len(ts)==17
    F = polynomial(interpolate(ts,ys))
    root = F.sqf_part().monic()
    assert root.degree()==4 and F.monic()==root**4
    ts = [0,1,2,5,6] if first else [0,1,4,5,7]
    vals = [pairing(*ij(t)).flatten()*int(root.eval(t)) % p for t in ts]
    return interpolate(ts,vals).reshape(5,8,8)


def coprime(forms,degree):
    g = sp.Poly(0,x,modulus=p)
    top = False
    for f in forms:
        a = sp.Poly(f,x,modulus=p)
        top |= a.degree()==degree
        g = g.gcd(a)
    assert top and g.degree()==0


def line_test(first):
    P = pencil(first)
    M = matrix_poly(P)
    d = sp.Poly(1+(8 if first else 11)*x+15*x**2,x,modulus=p)
    rng = np.random.default_rng(77)
    def indices():
        return rng.choice(8,4,replace=False).tolist()
    minors = [M.extract(indices(),indices()).det(method="domain-ge") for _ in range(2)]
    coprime([sp.Poly(f,x,modulus=p).exquo(d**3).as_expr() for f in minors],10)
    for target,h in [(cd,P),(ab,P.transpose(0,2,1))]:
        T,S = [matrix_poly(np.stack([target.decode(z[i]) for z in h])) for i in [0,1]]
        H = (T*(M[1,0] if target is cd else M[0,1])-S*M[0,0]).applyfunc(
            lambda e:sp.Poly(e,x,modulus=p).exquo(d).as_expr())
        V = sp.Matrix.vstack(sp.eye(3).reshape(1,9),H.reshape(1,9),(H*H).reshape(1,9))
        cols = [(0,1,2),(0,1,3),(0,2,5),(0,4,7),(0,1,5)]
        coprime([V[:,list(i)].det(method="domain-ge") for i in cols],18)
    print("PASS: rank at least four and regular slices along", "u" if first else "r")


if __name__=="__main__":
    regular(pairing(0,0))
    span()
    line_test(False)
    line_test(True)
