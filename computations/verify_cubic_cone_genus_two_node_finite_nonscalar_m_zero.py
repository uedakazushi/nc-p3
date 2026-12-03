#!/usr/bin/env python3
"""Exact nodal finite support cover for q(z)=z^2+n, including n=0.

Reconstructs all four original linear and all 24 original quadratic
relations.  The certificate proves support containments, not equality
of the full Schur ideals.  No n, resultant, or discriminant is inverted.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_node_finite_nonscalar as source
import verify_cubic_cone_genus_two_node_finite_nonscalar_frames as frames
from verify_cubic_cone_genus_two_node_finite_nonscalar_support import (
    eq, has_unit_entry, schur,
)

r, tau, u, w, m, n = source.r, source.tau, source.u, source.w, source.m, source.n
a, b, c, d, e = source.Y
A, N, x, y, z, lam, X, S, T = s.symbols('A N x y z lam X S T')
delta = r-tau


def canonical_data():
    cp = -(N*r**3+N*u+r**3-r**2*tau*u*w-r*w/tau+u*w**2)/r**2
    dp = (-N+r**3*u+r**2*tau*w-w**2)/r**2
    p = (N+u*w-r/tau)**2+N*(u-w)**2
    k = r**2/tau-r*u
    C = s.Matrix([
        [x+k*y, -y],
        [p*e+k*x-N*r**2*y, -x],
        [r**2*p*e-(N+w**2-w)*x
            +r*(N*u+u*w**2-u*w-r*(w-1)/tau)*y,
         -tau*p*e+tau*(N+w**2)*x/r**2
            +(-N*tau*u+r*w-tau*u*w**2)*y/r],
    ])
    den = S**2+N*r**2
    h = s.factor((C[2, 0]+(S+k)*C[2, 1]).subs(
        {x:S, y:1, e:den/p}, simultaneous=True))
    assert source.unit_on_chart(s.denom(s.cancel(h)))
    assert s.Poly(h, S).degree() == 3
    h3 = s.expand(sum(coef*S**i*T**(3-i)
        for (i,), coef in s.Poly(h, S).terms()))
    return cp, dp, p, k, C, h, h3


def verify_forced_plane(original, cp, dp):
    affine = original.subs({m:0, n:tau**2*N, e:1}, simultaneous=True)
    affine = affine.subs(a, A-tau*b-N)
    E = affine-affine[:, 3]*affine[1, :]/r**2
    eq(affine[1, 3], r**2)
    expected_q = s.Matrix([0, 0, -delta*tau**2*A, b*tau**2*delta])
    assert (affine[:, 2]-expected_q).applyfunc(s.cancel).is_zero_matrix
    ds = dp+A*(tau+1/r**2)
    cs = cp+A*u*(tau+1/r**2)-b*(r*tau+1/r)
    eq(E[0, 1], -tau*delta*(d-ds))
    eq(E[0, 0].subs(d, ds), r*tau**2*(c-cs))
    reduced = {c:cs, d:ds}
    eq(E[0, 19].subs(reduced, simultaneous=True), -A*tau**2*delta)
    eq(E[0, 11].subs(reduced, simultaneous=True), tau**2*(A*r**2+b)/r**2)
    return dict(affine_forced_plane='b=0, a=-n/tau^2',
        unit_pivot='L[1,3]=r^2', selected_original_columns=[0, 1, 11, 19],
        no_A_or_b_division=True)


def verify_conic(linear, cp, dp, p, C, h, h3):
    L = linear.subs({m:0, n:tau**2*N, e:1, b:0, a:-N}, simultaneous=True)
    L = L.subs({c:cp+x/r, d:dp+y}, simultaneous=True)
    E = L-L[:, 3]*L[1, :]/r**2
    actual = E.extract([0, 2, 3], [0, 1])*s.diag(1/tau**2, 1/(tau*delta))
    assert (actual-C.subs(e, 1)).applyfunc(s.cancel).is_zero_matrix
    eq(C.extract([0, 1], [0, 1]).det(), -(x**2+N*r**2*y**2-p*y*e))
    eq(s.Poly(h, S).LC(), -tau)
    parametrized = C.subs({x:p*S*T, y:p*T**2, e:S**2+N*r**2*T**2}, simultaneous=True)
    eq(parametrized.extract([0, 1], [0, 1]).det())
    eq(parametrized.extract([0, 2], [0, 1]).det(), p**2*T*h3)
    eq(parametrized.extract([1, 2], [0, 1]).det(), p**2*S*h3)
    # The parametrization is a conic isomorphism for p!=0.  In particular
    # [1:0] is the affine point x=y=0, and h3(1,0)=-tau excludes it.
    eq(h3.subs({S:1, T:0}), -tau)
    return dict(smooth_conic_condition='p!=0',
        conic='x^2+N*r^2*y^2-p*y*e=0',
        cubic=str(h3), cubic_leading_coefficient='-tau',
        conic_support_points_at_most=3)


def verify_boundary(original, h):
    M = original.subs(m, 0)
    F = tau*X**2+tau*(u+w)*X+r
    B = tau*X**2+tau*(u-w)*X-r
    det, E = schur(M.subs({e:0, d:1}), [0, 2], [1, 3])
    eq(det, -r**2*tau**2*delta)
    eq(E[0, 10], -r**4*tau**4*delta*b)
    eq(E[1, 11], -r*tau**4*delta*a*(c-u))
    eq(E[1, 15].subs({b:0, c:u}), r**4*tau**6*delta**2*a)
    branch = {a:0, b:0, c:u+X, n:tau**2*N}
    E15 = E[1, 15].subs(branch, simultaneous=True)
    E14 = E[1, 14].subs(branch, simultaneous=True)
    eq(E15, -r**3*tau**6*delta**2*X*((X+u)**2+N))
    eq(E14-tau*(X+u)*E15, r**3*tau**5*delta**2*B*F)
    eq((B*F).subs(X, 0), -r**2)
    eq(h.subs({S:r*(u+X), N:-(u+X)**2}, simultaneous=True), -B*F/tau)
    # d=e=0,c=1 is empty: the two unit equations force one point and a
    # third entry has the unit factor delta (m has already been set to 0).
    det, C0 = schur(M.subs({e:0, d:0, c:1}), [0, 3], [0, 3])
    eq(det, r**2*tau**3)
    eq(C0[0, 1], r**2*tau**4*delta*(a+tau*b))
    eq(C0[1, 10], r**4*tau**5*(a*r-1))
    assert has_unit_entry(C0.subs({a:1/r, b:-1/(r*tau)}, simultaneous=True))
    # The remaining projective line contributes exactly the two fixed points.
    det, D = schur(M.subs({e:0, d:0, c:0, b:1}), [1, 3], [1, 2])
    eq(det, tau**3*(a+tau)*delta**2)
    eq(D[1, 6], -a*tau**7*(a+tau)*delta**3*(a-delta)**2)
    for av in (0, delta):
        assert D.subs(a, av).applyfunc(s.cancel).is_zero_matrix
    det, Q0 = schur(M.subs({e:0, d:0, c:0, b:1, a:-tau}), [1, 3], [0, 2])
    eq(det, r**2*tau**4*delta)
    assert has_unit_entry(Q0)
    det, Pa = schur(M.subs({e:0, d:0, c:0, b:0, a:1}), [1, 2], [0, 2])
    eq(det, r**2*tau**3*delta)
    assert has_unit_entry(Pa)
    return dict(fixed_points=['[0:1:0:0:0]', '[r-tau:1:0:0:0]'],
        other_boundary='[0:0:u+X:1:0], (u+X)^2+N=F(X)B(X)=0',
        boundary_in_same_conic_cubic_cover=True,
        all_projective_charts_checked=True)


def verify_resultant_zero(p, C, h):
    cover = {N:-z**2/tau**2, u:(lam-z)/tau, w:z/tau+r/lam}
    eq(p.subs(cover, simultaneous=True))
    Delta = tau*r-lam**2+2*lam*z
    eq((w-u).subs(cover, simultaneous=True), Delta/(tau*lam))
    eq(h.subs(S, -r*z/tau).subs(cover, simultaneous=True))
    eq(h.subs(S, r*z/tau).subs(cover, simultaneous=True),
       4*r*z**2*Delta/(tau**2*lam**2))
    # For p=0 each conic component x=s*y has rank<=1 precisely when
    # h(s)=0, apart from the common point x=y=0. This is an identity of
    # all three two-row minors of the canonical linear Schur matrix.
    for sign in (-1, 1):
        slope = sign*r*z/tau
        Bline = C.subs(cover, simultaneous=True).subs(x, slope*y)
        hv = h.subs(S, slope).subs(cover, simultaneous=True)
        eq(Bline.extract([0, 1], [0, 1]).det())
        eq(Bline.extract([0, 2], [0, 1]).det(), y**2*hv)
        eq(Bline.extract([1, 2], [0, 1]).det(), slope*y**2*hv)
    # The first component belongs to the already certified seven-quartic
    # parameter family, without inverting z. The second component survives
    # only in the two-line nine-quartic family, or when the lines coincide.
    X0 = -lam/tau
    eq((w+X0+u+r/(tau*X0)).subs(cover, simultaneous=True))
    eq(-z**2+tau**2*(cover[u]+X0)**2)
    eq((tau**2*(u*w-r/tau)-z**2).subs(cover, simultaneous=True),
       -z*Delta/lam)
    return dict(resultant_zero_cover={str(k):str(v) for k, v in cover.items()},
        second_line_factor=str(Delta),
        one_line_support='z=0 or Delta!=0: one line plus two fixed points',
        two_line_support='Delta=0: at most two lines plus two fixed points',
        uniform_quartic_lower_bounds=[7, 9],
        D3_points_at_most=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    _, result = frames.construct_frames()
    original = result[1]['N'].row_join(result[2]['N'])
    cp, dp, p, k, C, h, h3 = canonical_data()
    plane = verify_forced_plane(original, cp, dp)
    conic = verify_conic(result[1]['N'], cp, dp, p, C, h, h3)
    boundary = verify_boundary(original, h)
    print('PASS node m=0,p!=0: complete original frames force at most five projective support points.', flush=True)
    zero = verify_resultant_zero(p, C, h)
    print('PASS node m=0,p=0: one/two-line cover, including z=0 and every parameter collision.', flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03', version=1,
            scope='finite node g12=1, detG=r/tau, r*tau*(r-tau)!=0, m=0',
            forced_plane=plane, conic=conic, boundary=boundary, resultant_zero=zero,
            claim='support containment from complete original frames'),
            ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
