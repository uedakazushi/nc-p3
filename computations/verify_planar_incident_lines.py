"""Exact checks for planar incidence, over QQ and rational function fields.
This checks identities and examples, not an enumeration of all AS edges.
"""
from itertools import combinations, combinations_with_replacement
from math import prod

import sympy as sp

x, y, z, a, b, s = sp.symbols("x y z a b s")
xyz = (x, y, z)
quadrics = [prod(pair) for pair in combinations_with_replacement(xyz, 2)]


def grad(g):
    return sp.Matrix([sp.diff(g, v) for v in xyz])


def column(alpha):
    monomials = [prod(c) for c in combinations_with_replacement(xyz, 3)]
    return sp.Matrix([p.coeff_monomial(m) for p in map(lambda f: sp.Poly(f, *xyz), alpha)
                      for m in monomials])


def check_exterior():
    columns = [column(h*grad(g)-g*grad(h)) for g, h in combinations(quadrics, 2)]
    assert sp.Matrix.hstack(*columns).rank() == 15


def check_conic():
    theta = y*grad(x)-x*grad(y)
    rows = []
    for q in quadrics:
        i, j, k = (sp.degree(q, u) for u in xyz)
        form = a*q*theta + b*(x*y*grad(q)-q*grad(x*y))
        diagonal = sp.Matrix([a+(i-1)*b, -a+(j-1)*b, k*b])
        assert (sp.diag(*xyz)*form - x*y*q*diagonal).expand().is_zero_matrix
        if not k:
            form = q*theta
        rows.append(column(form))
    for u, v in [(1, 0), (-1, 1), (0, 1), (1, 1)]:
        assert sp.Matrix.hstack(*rows).subs({a: u, b: v}).rank() == 6
    q = sum(c*m for c, m in zip(sp.symbols("c:6"), quadrics, strict=True)).subs(z, 1)
    A, B = q + b*q.diff(x), b*q.diff(y)
    assert (A - b*A.diff(x) + b**2*A.diff(x, 2) - q).expand() == 0
    assert (B - b*A.diff(y) + b**2*A.diff(x, y)).expand() == 0


def check_collision():
    # One triple and the remaining simple factor. The residues sum to zero.
    v, u = a*x+b*y, x+2*y
    lines = [z+s*v+s*s*u/2, z-s*v+s*s*u/2, z, y]
    weights = [1/s**2, 1/s**2, a-2/s**2, -a]
    form = sum((w*prod(lines[:i]+lines[i+1:])*grad(l)
                for i, (l, w) in enumerate(zip(lines, weights, strict=True))), sp.zeros(3, 1))
    limit = form.applyfunc(lambda h: sp.cancel(h).subs(s, 0))
    target = z**3*y*(a*(grad(z)/z-grad(y)/y)+grad(u/z-v**2/z**2))
    assert (limit-target).applyfunc(sp.cancel).is_zero_matrix


def check_flag():
    d, K, P, U, L, T, H, J = sp.symbols("d K P U L T H J")
    F = sp.Matrix([-d*x**2-s*x*y, K*x**2-3*d*x*y-2*s*y**2])
    corrected = (F-F.jacobian((x, y)).trace()*sp.Matrix([x, y])/5).expand()
    assert list(corrected) == [0, K*x**2-2*d*x*y-s*y**2]
    # For d=1, s=0 use old x=X+h, y=Y+c*X+j.
    h, c, j = sp.symbols("h c j")
    p = -x**2+P*x+U*y+L
    q = K*x**2-3*x*y+T*x+H*y+J
    m = {x: x+h, y: y+c*x+j}
    p1, q1 = [sp.Poly(g.subs(m, simultaneous=True), x, y) for g in (p, q-c*p)]
    c0 = K/2
    h0 = (P+U*c0)/2
    j0 = q1.coeff_monomial(x).subs({c: c0, h: h0, j: 0})/3
    for poly, term in ((p1, x), (q1, x*x), (q1, x)):
        assert poly.coeff_monomial(term).subs({c: c0, h: h0, j: j0}).expand() == 0
    assert sp.expand(6*(H+P)**2-25*H*P-(2*H-3*P)*(3*H-2*P)) == 0


def check_difference():
    lines = [x, y, z, x+y+z]
    alpha = sum((w*prod(lines[:i]+lines[i+1:])*grad(l)
                 for i, (w, l) in enumerate(zip((1, 2, 4, -7), lines, strict=True))), sp.zeros(3, 1))
    assert sp.gcd_list(list(alpha)) == 1
    F = sp.Matrix([alpha[j].diff(xyz[i])-alpha[i].diff(xyz[j])
                   for i, j in ((1, 2), (2, 0), (0, 1))])/4
    assert (F.cross(sp.Matrix(xyz))-alpha).expand().is_zero_matrix
    delta = sp.Matrix.hstack(sp.Matrix(xyz), F, F.jacobian(xyz)*F).det().expand()
    assert delta != 0 and sp.rem(delta, prod(lines), x, y, z) == 0


if __name__ == "__main__":
    check_exterior()
    check_conic()
    check_collision()
    check_flag()
    check_difference()
    print("PASS: exterior inverse, conic pencil, triple limit, flag, proper divisor")
