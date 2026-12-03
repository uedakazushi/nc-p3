#!/usr/bin/env python3
"""All support charts for an attached triangular node with nonzero normal jet.

2026-12-03 / v1. Rebuild the original complete 4/24 relation frames, use only
unit Schur pivots, and verify the two-polynomial support containment and every
projective boundary. The geometric gcd argument and mark counts are proved in
the corresponding Japanese section. Quartic bounds have a separate original
operator verifier; no scratch or cached coefficient frame is read here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from verify_cubic_cone_genus_two_attached_node_relations import construct_frames


def zero(value):
    if isinstance(value, sp.MatrixBase):
        assert all(sp.cancel(entry) == 0 for entry in value)
    else:
        assert sp.cancel(value) == 0, sp.factor(value)


def schur(matrix, rows, columns, determinant):
    block = matrix.extract(rows, columns)
    zero(block.det() - determinant)
    inverse = block.inv()
    remaining = [i for i in range(matrix.rows) if i not in rows]
    return (matrix.extract(remaining, range(matrix.cols))
            - matrix.extract(remaining, columns) * inverse
            * matrix.extract(rows, range(matrix.cols))).applyfunc(sp.cancel)


def coordinate_changes(data):
    r, u, v, j, s = source.r, source.u, source.v, source.j, source.jet
    t, U, V = source.t, source.U, source.V
    # U_old=s U_new, hence (j,v,s)_new=(j/s^2,v/s,1).
    change = {j: j/s**2, v: v/s, s: 1}
    for f, weight in zip(data['inputs'], (s**2, s, s**2, 1, 1)):
        zero(f.subs(U, s*U) - weight*f.subs(change, simultaneous=True))
    for f, weight in zip(data['old_kernel'], (s, 1, 1, 1)):
        zero(f.subs(U, s*U) - weight*f)

    # A cube-root base change preserves <1+t^3,t,t^2> and s=1.
    xi = sp.symbols('xi')
    change = {r: r/xi, v: v/xi, j: j/xi**2, s: 1}
    for f, weight in zip(data['inputs'], (xi, xi, xi**2, xi**2, 1)):
        difference = (f.subs({t: xi*t, U: xi*U, s: 1}, simultaneous=True)
                      - weight*f.subs(change, simultaneous=True))
        numerator = sp.fraction(sp.cancel(difference))[0]
        zero(sp.rem(numerator, xi**3-1, xi))
    for f, weight in zip(data['old_kernel'], (1, 1, xi, xi**2)):
        difference = (f.subs({t: xi*t, U: xi*U}, simultaneous=True)
                      - weight*f.subs(r, r/xi))
        zero(sp.rem(sp.fraction(sp.cancel(difference))[0], xi**3-1, xi))
    return dict(nonzero_jet_scaling=True, cube_root_base_change=True,
                original_inputs_and_old_kernel_both_checked=True)


def verify():
    data, frames = construct_frames('triangular')
    a, b, c, d, e = data['variables']
    r, u, v, j, s = source.r, source.u, source.v, source.j, source.jet
    z, zeta = sp.symbols('z zeta')
    L = frames[1]['normalized_matrix']
    N = frames[2]['normalized_matrix']
    full = L.row_join(N).subs(s, 1)
    changes = coordinate_changes(data)

    # d=1: both pivot entries are units on the original parameter chart.
    affine = full.subs(d, 1)
    S = schur(affine, (0, 1), (2, 3), 1/(r*u))
    zero(S[0, 17] - (-a+c*r**2*u**2-c*r**2-j+r*u*v)/(r**4*u**2))
    zero(S[1, 17] - (-a*r**2*u-b*r**2+c*e*r**3*u**2-c*r*u**2
                          +c*r+e*r**2*u*v-j*r**2*u-u*v)/(r**4*u**2))
    delta = u**2-1
    B, B0 = r**3+u, r**3*u+1
    T = delta*z+v
    A, C = -j+r*T/u, (z-v)/(r*u)
    P = A-u**2*z**2
    Q = u**2*A-(z-v)**2
    F = ((r**3*u**3+1)*z**2-(r*B*delta+2*v)*z
         +B*(j*u-r*v)+v**2)
    J = v**2+delta*B0*z**2-delta*B*A/u
    coordinates = {a: A, c: C, b: u*z*e-B0*T/(r**2*u)}
    reduced = S.subs(coordinates, simultaneous=True).applyfunc(sp.cancel)
    zero(reduced[:, 17])
    zero((A+C*r**2+j)/(r*u)-z)
    zero(F+Q+r**3*u*P)
    zero(reduced[0, 22]-F/r**2)
    zero(reduced[0, 0]-(r**2*e*P+J)/r)
    assert sp.Poly(P, z).degree() == 2 and sp.Poly(P, z).LC() == -u**2
    assert sp.Poly(J, z).degree() <= 2

    # P=F=0 has two square-root alternatives. The second is empty off z=0.
    plus = {v: -delta*z, j: -u**2*z**2}
    minus = {v: (u**2+1)*z, j: 2*r*u*z-u**2*z**2}
    for substitution in (plus, minus):
        zero(P.subs(substitution, simultaneous=True))
        zero(F.subs(substitution, simultaneous=True))
    zero(J.subs(plus, simultaneous=True))
    zero(J.subs(minus, simultaneous=True)-4*u**2*z**2)
    line_parameters = {j: -zeta**2, v: -(u-1/u)*zeta}
    line_point = {a: zeta**2, c: zeta/r, b: zeta*e}
    zero(S.subs(line_parameters, simultaneous=True).subs(line_point, simultaneous=True))

    # d=0,e=1: c=a=0, then P(b/u)=F(b/u)=0; only one point per root.
    boundary_e = full.subs({d: 0, e: 1}, simultaneous=True)
    Se = schur(boundary_e, (0, 2), (1, 3), r*u)
    zero(Se[0, 14]+c*r)
    zero(Se[0, 0]-(-a*u-c*r**2*u+c*r**2))
    edge = Se.subs({a: 0, c: 0}, simultaneous=True)
    zero(edge[1, 14]+u*P.subs(z, b/u)/r)
    zero(edge[1, 21]-u**2*(F+r**3*u*P).subs(z, b/u))

    # d=e=0,b=1: a unit residual excludes the entire chart.
    boundary_b = full.subs({d: 0, e: 0, b: 1}, simultaneous=True)
    Sb = schur(boundary_b, (0, 3), (0, 1), 1)
    zero(Sb[1, 14]-1)

    # b=d=e=0: one original mixed minor gives the two stated points.
    last = full.subs({b: 0, d: 0, e: 0}, simultaneous=True)
    mixed_minor = last.extract((1, 2, 3), (0, 2, 11)).det()
    zero(mixed_minor+a**3*(a*r*u+c*B0)/r**5)

    # Every coefficient of F is retained, including degree-drop strata.
    forced_v = -r*B*delta/2
    coefficients = sp.Poly(F, z).all_coeffs()
    zero(coefficients[0]-(r**3*u**3+1))
    zero(coefficients[1].subs(v, forced_v))
    zero(coefficients[2].subs(v, forced_v)
         -B*(j*u+r**2*B*(u**4-1)/4))
    main_j = r**2*B*(1-u**4)/(4*u)
    normalized_main = {u: -1/r, v: forced_v.subs(u, -1/r),
                       j: main_j.subs(u, -1/r)}
    zero(F.subs(normalized_main, simultaneous=True))
    # Extra B=0 gives u=-r^3, r^12=1; after ru=-1 this is r^4=1.
    zero(F.subs({u: -r**3, v: 0}, simultaneous=True)-(1-r**12)*z**2)
    zero(F.subs({r: sp.I, u: sp.I, v: 0}, simultaneous=True))
    zero(F.subs({r: -sp.I, u: -sp.I, v: 0}, simultaneous=True))

    # Polynomial projective parametrization on F=0, valid also if J=0.
    projective = sp.Matrix([r**2*A*P, -u*z*J-B0*T*P/u,
                            r**2*C*P, r**2*P, -J])
    affine_vector = sp.Matrix([A, u*z*e-B0*T/(r**2*u), C, 1, e])
    zero(projective-r**2*P*affine_vector.subs(e, -J/(r**2*P)))
    assert all(sp.Poly(value, z).degree() <= 3 for value in projective)
    assert sp.Poly(projective[3], z).LC() == -r**2*u**2
    # At P=0,J!=0 the point is precisely the e=1 boundary above.
    remainder = projective+J*sp.Matrix([0, u*z, 0, 0, 1])
    for value in remainder:
        zero(sp.rem(sp.fraction(sp.cancel(value))[0], sp.fraction(sp.cancel(P))[0], z))

    print('attached triangular node, nonzero jet: all original support charts PASS', flush=True)
    return dict(original_linear_rank=frames[1]['certificate']['rank'],
        original_quadratic_rank=frames[2]['certificate']['rank'],
        complete_frames_rebuilt=True, normalized_jet=1, coordinate_changes=changes,
        affine_two_equations=True, all_projective_boundary_charts=True,
        boundary_points=['[0:0:1:0:0]', '[-(r^3*u+1)/(r*u):0:1:0:0]'],
        nonzero_F_mark_bounds=[4, 6, 8], zero_F_all_strata_covered=True,
        zero_F_total_curve_degree_at_most=3, zero_F_mark_bound=12,
        no_division_by_root_discriminant_or_joint_eigenvalue_difference=True,
        support_containment_not_full_fitting_ideal_equality=True,
        quartic_verifier='verify_cubic_cone_genus_two_attached_node_triangular_quartics.py')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
