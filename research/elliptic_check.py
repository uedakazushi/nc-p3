"""Checks for papers/elliptic-equivalences.tex. Run Python 3 with sympy + python-flint."""
from itertools import combinations, product
from pathlib import Path
import sys
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_negative_component_point_graph as frame


def quotient():
    Z, x, u, v = s.symbols("Z x u v")
    B = -(1 + 2*x)/(2 + Z*x)
    J = 1/(Z*x)
    BJ = s.cancel(B.subs(x, J))
    assert s.cancel(BJ - J.subs(x, B)) == 0
    elements = (x, B, J, BJ)
    I = s.cancel(sum(elements))
    assert max(s.degree(t, x) for t in I.as_numer_denom()) == 4
    ip, im = x+B-J-BJ, x-B+J-BJ
    assert s.cancel(ip) and s.cancel(im)
    for g, sign in ((B, 1), (J, -1)):
        dg = s.diff(g, x)
        assert s.cancel(g.subs(x, g) - x) == 0
        for f, e in ((I, 1), (ip, sign), (im, -sign)):
            assert s.cancel(f.subs(x, g) - e*f) == 0
        assert s.cancel(s.diff(I, x).subs(x, g)*dg-s.diff(I, x)) == 0
        for form, chi in ((u+v, sign), (u-v, -sign)):
            assert s.expand(form.xreplace({u: sign*dg*v, v: sign*dg*u}) - chi*dg*form) == 0
    print("V4 orbit sum degree 4, two characters and derivative multipliers: OK")


def graph(right):
    # Compare both projective ideals on each chart; independent of Singular.
    E, Xs = frame.evaluation(), frame.x
    if right:
        E = s.Matrix.vstack(*[(E.row(i).jacobian(Xs).T*s.Matrix(Xs)).T for i in range(6)])
    X, Y, Z, T = Xs
    H1, H2 = frame.quadrics(right)
    minors = [E.extract(I, range(4)).det(method='domain-ge')
              for I in combinations(range(6), 4)]
    field = s.QQ.frac_field(frame.a,frame.b,frame.c,frame.d,frame.z)
    lo = [Z, T, X**2-(frame.z if right else 1)*Y**2]
    hi = [X, Y, Z**2-(1 if right else frame.z)*T**2]
    for gens in ([H1, H2], lo, hi):
        G = s.groebner(gens, *Xs, domain=field)
        assert all(G.reduce(f)[1]==0 for f in minors)
    # The elliptic curve and the two pairs are disjoint at the sample.
    # The product of their ideals equals their intersection locally.
    ev = E.subs(frame.sample)
    small = [ev.extract(I,J).det() for I in combinations(range(6),3)
             for J in combinations(range(4),3)]
    for t in Xs:
        ys = [a for a in Xs if a != t]
        def gb(polys):
            return s.groebner([p.subs(frame.sample).subs(t,1) for p in polys],
                              *ys, order="grevlex", domain=s.QQ)
        G = gb(minors)
        for p,q,r in product([H1,H2],lo,hi):
            assert G.reduce(s.expand((p*q*r).subs(frame.sample).subs(t,1)))[1] == 0
        assert gb(small).reduce(s.Integer(1))[1] == 0
        for gens in (lo,hi):
            assert gb(gens+[H1,H2]).reduce(s.Integer(1))[1] == 0
    print("right" if right else "left", "generic inclusion, four charts, rank and disjointness: OK")


def two_pencils():
    # Populate the thin part of a tensor using just the two transpositions.
    u,v,up,vp,w,t,wp,tp = s.symbols("u v up vp w t wp tp")
    a, b = (u,-v,up,-vp), (w,-t,wp,-tp)
    W = {}
    for i,k in product(range(4), repeat=2):
        j,l = i^2, k^3
        for ii,kk in ((i,k),(k,i)):
            for jj,ll in ((j,l),(l,j)):
                key = ii,jj,kk,ll
                assert W.setdefault(key, a[i]*b[k]) == a[i]*b[k]
    def corner(r,c):
        return s.Matrix(2,2,lambda i,k: W[i+r,i+r,k+c,(k+c)^1])
    U,V = corner(0,2),corner(2,0)
    assert U.det() == -V.det() == up*vp*w*t-u*v*wp*tp
    x,y = s.symbols("x:4"),s.symbols("y:4")
    d,e = (s.Matrix([x[i]*y[i^j] for i in range(4)]) for j in (0,1))
    F,FB = u*x[0]*y[2]+v*x[1]*y[3],up*x[2]*y[0]+vp*x[3]*y[1]
    G,GB = w*x[0]*y[3]+t*x[1]*y[2],wp*x[2]*y[1]+tp*x[3]*y[0]
    cross = d[:2,:].T*U*e[2:,:] - d[2:,:].T*V*e[:2,:]
    assert s.expand(cross[0] - FB*G + F*GB) == 0
    # Equal polarizations: test the two repeated columns and determinant.
    same = {up:-u,vp:-v,wp:-t,tp:-w}
    S,R = s.Matrix([-u*w,v*t]),s.Matrix([-u*t,v*w])
    assert U.xreplace(same) == S.row_join(-S)
    assert V.xreplace(same) == R.row_join(-R)
    T = s.Matrix(2,2,s.symbols("T:4"))
    det = (T*S).row_join(R).det()
    assert det.subs(u,0) == T[0,1]*v**2*t*w
    # The pencil of squares specializes the forbidden pairs to det = 0.
    roots = {u:x[1]*x[3],v:-x[0]*x[2],w:x[1]*x[2],t:-x[0]*x[3]}
    A,B = s.Matrix([x[0]**2,x[1]**2]),s.Matrix([x[2]**2,x[3]**2])
    J = s.Matrix([[0,-1],[1,0]])
    assert S.xreplace(roots) == x[2]*x[3]*J*A
    assert R.xreplace(roots) == -x[0]*x[1]*J*B
    assert s.expand(det.xreplace(roots) +
                    s.prod(x)*(A+T.T*B).T.dot(J*A)) == 0
    z,h = s.symbols("z h")
    H = s.Matrix([[z+h,-2*z*h],[2,-z-h]])/(z-h)
    for m,eps in ((z,1),(h,-1)):
        assert ((H-eps*s.eye(2))*s.Matrix([m,1])).applyfunc(s.cancel) == s.zeros(2,1)
    X,Y,Z = H[0,0],H[0,1],H[1,0]
    assert s.cancel(Y**2*Z**2-(1-X**2)**2) == 0
    print("thick blocks, two pencils, both determinants and affine quotient: OK")


def nodal_quotient():
    D,p,r,h = s.symbols("D p r h")
    P,Y = p*r, p**2 + D*r**2
    shift = {p:h*r, r:p/h, D:h**2}
    inverse = {D:1/D, p:r, r:p}
    z,j = (D+1)/(D-1),Y/(D-1)
    A,B,C = z**2,z*j,j**2
    for f in (P,A,B,C):
        assert s.cancel(f.xreplace(shift) - f.subs(D,h**2)) == 0
        assert s.cancel(f.xreplace(inverse) - f) == 0
    delta = s.prod((p+i)**2 - D*(r+i)**2 for i in (1,-1))
    assert s.cancel(delta/(D-1)**2 - (C-2*B+A-(A-1)*(P-1)**2)) == 0
    assert s.cancel((p**2-D*r**2)**2/(D-1)**2 - (C-(A-1)*P**2)) == 0
    print("nodal inversion, shift, period and collision equations: OK")


def isolated():
    z = frame.z
    E = frame.evaluation().subs(frame.sample).applyfunc(s.expand)
    # Exact ranks in Q(sqrt(3)) at the same sample as the chart test.
    r = s.sqrt(frame.sample[z])
    points = [((1,i,0,0), (0,0,-i,1)) for i in (-1,1)]
    points += [((0,0,i*r,1), (-i*r,1,0,0)) for i in (-1,1)]
    for (p,y),(q,_) in product(points, repeat=2):
        A = E.subs(dict(zip(frame.x, q)))
        assert E.subs(dict(zip(frame.x, p))) * s.Matrix(y) == s.zeros(6,1)
        D = (E*s.Matrix(y)).jacobian(frame.x).row_join(A)
        assert D.rank()==5+(p==q)
    print("isolated mixed evaluation ranks over Q(sqrt(3)): 4 x 6, 12 x 5")


if __name__ == "__main__":
    assert __debug__
    quotient()
    two_pencils()
    nodal_quotient()
    isolated()
    for side in (False, True):
        graph(side)
