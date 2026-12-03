#!/usr/bin/env python3
"""All support charts for the separate-point triangular nodal (1,3) family.

2026-12-03 / v1. Reconstruct the complete original 4/24 relations before
setting g12=0. The lambda=0 locus is retained and has a common zero of
every original quadratic relation. On lambda!=0 a genuine quadratic in
x=r*d/e controls all affine fibres and their projective boundary points.
Only support containment, not an all-degree Fitting-ideal equality, is used.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source
from verify_cubic_cone_genus_two_node_one_three_quadratic_relations import construct_frames

r, alpha, lam = source.r, source.alpha, source.lam
u, v, x = sp.symbols('u v x')
a, b, c, d, e = source.Y


def zero(value):
    source.zero(value)


def schur(matrix, rows, columns, determinant):
    block = matrix.extract(rows, columns)
    zero(block.det()-determinant)
    remaining = [i for i in range(matrix.rows) if i not in rows]
    return (matrix.extract(remaining, range(matrix.cols))
        -matrix.extract(remaining, columns)*block.inv()
        *matrix.extract(rows, range(matrix.cols))).applyfunc(sp.factor)


def verify():
    data, L, N, certificate = construct_frames('separate', 'g11')
    replacement = {source.g11: u, source.g21: v, source.g12: 0}
    L = L.subs(replacement, simultaneous=True).applyfunc(sp.factor)
    N = N.subs(replacement, simultaneous=True).applyfunc(sp.factor)
    T = L.row_join(N)
    assert certificate['all_parameter_complete_frame'] and certificate['rank'] == 36

    # D3 lies on the a,c line, with exactly one possible projective point.
    zero(L.extract((0, 1), (2, 3)).det()+e**2/u)
    zero(L.subs(e, 0).extract((1, 3), (0, 3)).det()+d**2*r/u)
    zero(L.subs({d: 0, e: 0}, simultaneous=True).extract((0, 3), (0, 2)).det()-b**2/r)
    ac = T.subs({b: 0, d: 0, e: 0}, simultaneous=True).applyfunc(sp.factor)
    zero(ac[:2, :])
    zero(ac.subs({a: 1, c: 0}, simultaneous=True).extract((2, 3), (0, 1)).det()-r/u)
    zero(ac.extract((2, 3), (0, 9)).det()-c*(a*r+c*lam)**2/(r*u**2))
    Q = T.subs({a: -lam, b: 0, c: r, d: 0, e: 0}, simultaneous=True)
    zero(Q[:2, :]); zero(Q[2, :]+r*Q[3, :])
    zero(Q.subs(lam, 0))
    zero(Q[2, 0]-r*lam/u)

    # e=1: four necessary equations with no forbidden parameter division.
    S = schur(T.subs(e, 1), (0, 1), (2, 3), -1/u)
    A = c-alpha**2
    first = lam*r*A+(u**2-1)*r*d-alpha-u*v
    second = a*r+alpha*r**2*u-b*d*r*u**2+b*u*v-d
    third = A*(r*b-2)-2*alpha*(r*d+alpha)
    fourth = (r**3+u)*A-u*((r*d)**2-alpha**2)
    zero(S[0, 8]-first/u**2)
    zero(S[1, 8]-second/u**2)
    zero(S[0, 10]-third)
    zero(S[1, 10]-fourth/(r*u))
    A_x = (alpha+u*v-(u**2-1)*x)/(lam*r)
    F = lam*r*u*(x**2-alpha**2)+(r**3+u)*((u**2-1)*x-alpha-u*v)
    zero((r**3+u)*A_x-u*(x**2-alpha**2)+F/(lam*r))
    assert sp.Poly(F, x).degree() == 2
    zero(sp.Poly(F, x).LC()-lam*r*u)
    # A=0 implies x=-alpha even at alpha=0; no division by alpha.
    zero((x+alpha)**2-(x**2-alpha**2)-2*alpha*(x+alpha))
    h = v+alpha*u
    zero((lam*r*0+(u**2-1)*x-alpha-u*v).subs(x, -alpha)+u*h)
    root_line = {v: -alpha*u, c: alpha**2, d: -alpha/r,
                 a: -alpha*(1+r**3*u)/r**2}
    zero(S.subs(root_line, simultaneous=True))

    # e=0,d=1 is empty: after b=0, two Schur entries sum to u^2.
    Sd = schur(T.subs({e: 0, d: 1}, simultaneous=True), (1, 3), (0, 3), -r/u)
    zero(Sd[0, 1]-b*u**2/r)
    zero((Sd[1, 1]+Sd[0, 9]).subs(b, 0)-u**2)

    # e=d=0,b=1: c=0 and the two possible root-associated boundary points.
    Sb = schur(T.subs({e: 0, d: 0, b: 1}, simultaneous=True), (0, 3), (0, 2), 1/r)
    zero(Sb[0, 4]+c*u)
    Sb = Sb.subs(c, 0).applyfunc(sp.factor)
    X = a*r
    J = X*(u**2-1)-u*(v+alpha*u)
    quad = (X+u*v)**2-alpha**2*u**4
    zero(Sb[1, 1]+J/u)
    zero(Sb[1, 18]-quad/(r*u))
    zero(quad-u**4*X*(X-2*alpha)-J*(J-2*u**2*(X-alpha)))
    h_plus = v-alpha*u+2*alpha/u
    zero(J.subs(a, 0)+u*h)
    zero(J.subs(a, 2*alpha/r)+u*h_plus)
    # The first boundary point is the extra line's infinity point.
    zero(Sb.subs({a: 0, v: -alpha*u}, simultaneous=True))
    zero(Sb.subs({a: 2*alpha/r, v: alpha*u-2*alpha/u}, simultaneous=True))
    zero(A_x.subs({x: -alpha, v: -alpha*u}, simultaneous=True))
    zero(A_x.subs({x: alpha, v: alpha*u-2*alpha/u}, simultaneous=True))
    zero(F.subs({x: -alpha, v: -alpha*u}, simultaneous=True))
    zero(F.subs({x: alpha, v: alpha*u-2*alpha/u}, simultaneous=True))
    # Both labels coincide if alpha=0, so no root is counted twice.
    zero((2*alpha/r).subs(alpha, 0))

    print('separate triangular: all projective support charts and one D3 point PASS', flush=True)
    return dict(original_R2_shape=certificate['original_shape'], original_R2_rank=36,
        complete_original_R1_R2_reconstructed=True,
        D3_point='[-lambda:0:r:0:0]',
        lambda_zero_all_original_R1_R2_zero=True,
        lambda_nonzero_affine_polynomial=str(F),
        affine_degree=2, affine_leading_coefficient='lambda*r*u',
        affine_extra_line_condition='v+alpha*u=0',
        universal_line='b=d=e=0',
        extra_line_coordinates={'a': '-alpha*(1+r^3*u)/r^2', 'c': 'alpha^2',
                                'd': '-alpha/r', 'e': '1', 'b': 'free'},
        boundary_points_assigned_to_same_two_roots=True,
        mark_bounds={'no_extra_line': {'m2': 5, 'm3': 1},
                     'extra_line': {'m2': 7, 'm3': 1}},
        alpha_zero_u_squared_one_r_cubed_plus_u_zero_retained=True,
        support_containment_not_all_degree_Fitting_ideal_equality=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = verify()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n')
