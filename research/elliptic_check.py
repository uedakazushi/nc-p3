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
    isolated()
    for side in (False, True):
        graph(side)
