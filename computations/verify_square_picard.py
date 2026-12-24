"""Exact checks for the genus one complete intersections of pure square."""
from itertools import combinations, combinations_with_replacement, product
from collections import Counter

import sympy as sp

from square_picard import (X, Y, x, y, z, w, s, r, invariants, quadrics,
                           relations, pencil_kind)


def verify_cone():
    a, b, c, d, e, u = sp.symbols("a b c d e u")
    h = a*s**4+b*s**3*r+c*s*s*r*r+d*s*r**3+e*r**4
    for source, target in ((s, s+u*r), (r, r+u*s)):
        for i, j in zip(invariants(h), invariants(h.subs(source, target)), strict=True):
            assert sp.expand(i-j) == 0
    i, j = invariants(s*r*(s-r)*(s-u*r))
    assert sp.expand(4*i**3-j**2-27*u**2*(u-1)**2) == 0
    monomials = [a*b for a, b in combinations_with_replacement(X, 2)]
    rows = []
    for f, g in combinations(monomials, 2):
        jac = sp.Matrix([f, g]).jacobian(X)
        minors = [sp.Poly(jac[:, [i, j]].det(), *X)
                  for i, j in combinations(range(4), 2)]
        rows.append([p.coeff_monomial(m) for p in minors for m in monomials])
    assert sp.Matrix(rows).rank() == 45


def verify_additive():
    pairs = [
        (x*y, x*z+y*w), (x*y, -y*w+z*z/2),
        (x*y, -y*w+(z*z-x*x)/2), (x*y-x*x/2, -y*w+z*z/2),
        (2*x*w+2*y*z, 2*x*z+y*y), (2*x*z+y*y, 2*x*y+w*w),
        (x*x+y*y+z*z, y*y+2*z*z), (2*x*y+z*z, y*y+z*z),
        (2*x*z+y*y, 2*y*z), (x*y, x*z),
    ]
    for k in range(4):
        q = sum(h**2 for h in X[:k])
        if k:
            pairs.append((w*w, q))
        if k < 3:
            pairs.append((w*w, q+2*w*X[k]))
    assert Counter(pencil_kind(f, g) for f, g in pairs) == {
        "additive": 14, "incident": 1, "transverse": 1}


def verify_polygon():
    t, a, c, d = sp.symbols("t A C D")
    R = relations(a, c, d, t)
    X1, Y1, Z1, W1 = Y
    coeff = sp.Matrix([[f.expand().coeff(i).coeff(j) for i, j in
                        [(x,Y1),(y,Z1),(z,W1),(x,W1),(x,Z1),(y,W1)]] for f in R])
    assert coeff.det() == 1
    p = (s, s**2, s**3, s**4+1)
    q = (s, s**2, s**3, s**4+t**2)
    for f in R:
        assert f.subs({**dict(zip(X+Y, p+q, strict=True)),
                       a:1, c:1, d:1}).expand() == 0
        for i, j in ((0, 2), (1, 3)):
            assert (t*f.expand().coeff(X[i]).coeff(Y[j])
                    + f.expand().coeff(X[j]).coeff(Y[i])).expand() == 0
    L = c*z*z+d*x*x
    U = t*w+(1-t)*(c*z*z-t*d*x*x)
    chart = {X1:x, Y1:1, Z1:z, W1:U, y:1, a:x*z}
    assert all((f.subs(chart)-v).expand()==0 for f, v in zip(
        R, (0, 0, (t-1)*z*(w-L), t*(1-t)*x*(w-L), 0, 0), strict=True))
    assert (U.subs(w,L)-(c*z*z+t*t*d*x*x)).expand()==0
    weights = sp.Matrix([[-1,2,-1,0],[0,-1,2,-1],[2,-1,0,-1]])
    assert weights.rank()==3
    assert weights[:2,:]*sp.Matrix([-3,-1,1,3])==sp.zeros(2,1)
    assert weights[1:,:]*sp.Matrix([0,1,0,-1])==sp.zeros(2,1)
    for mask in product((0, 1), repeat=3):
        assert pencil_kind(*quadrics(*mask))=="multiplicative"


if __name__ == "__main__":
    verify_cone()
    verify_additive()
    verify_polygon()
    print("rank 45, quartic shears, 14 additive pencils and 2 plane-line pairs")
    print("8 polygon supports, nodal conditions, chart and weights verified")
