#!/usr/bin/env python3
"""Exclude every original monic H5 with two free first-near centres.

2026-12-03 / v1.  The h=0 original linear rank is at most 15 at every
specialization.  For h!=0 four polynomial original relations force both
high-generator loci into one projective line.  The original quartic
operator has generic rank 61, hence I4>=9 over the entire integral base.
Together with actual End=H5 the finite-window quartic bound is <=8.
No rho, residual discriminant, or b^2+b+1 is inverted.  This file does
not apply a five-input bound to either remaining nonmonic H6 chart.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_two_residual as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

zero = source.common.zero


def linear_rank_zero(verbose=False):
    data = source.model()
    data = dict(data,
        inputs=[sp.expand(f.subs(source.h, 0)) for f in data['inputs']],
        parameters=tuple(x for x in data['parameters'] if x != source.h))
    operator, powers, denominator, monomials = source.relation_operator(data, 1)
    certificate = {}
    frame = polynomial_kernel_flint(operator, data['parameters'],
        certificate=certificate, verbose=verbose, name='free_two_monic_h_zero_R1')
    assert operator.shape == (23, 20)
    zero(denominator-source.b)
    assert certificate['rank'] == 15 and frame.rows == 5
    print('free two monic h=0: original rank <=15 at every specialization PASS', flush=True)
    return dict(original_shape=list(operator.shape), denominator=str(denominator),
        generic_rank=15, generic_kernel_dimension=5,
        all_original_rows_verified=True, uniform_rank_upper_bound=15,
        method='rank specialization on the integral h=0 parameter base',
        actual_window_required_rank=16,
        specialized_generic_frame_independence_claimed=False)


def support(verbose=False):
    data = source.model()
    operator, powers, denominator, monomials = source.relation_operator(data, 1)
    b, h, rho, r = source.b, source.h, source.rho, source.r
    g, ell, c, d = source.g, source.ell, source.c, source.d
    z0, z1, z2, z3, z4 = data['variables']
    k, S, R = b+1, b*b+b+1, r+rho
    P, Q = h*S-k, h*r*S-k*R
    D = b*h*rho*S+g*P
    alpha = b*b*h*(g-rho)-g*h*k*P+b*k*R
    beta = (-b*h*h*k*S*rho*rho+b*h*S*r*r-b*c*h*h*S-b*k*R*R
        +ell*h*P+g*(-h*h*S*(r-rho)+h*r*(S+k)-b*b*h*rho-k*R))
    C0 = sp.Matrix([b*b*h*z2+alpha*z3+beta*z4,
        -b*b*h*k*z3+b*h*(g*P+b*k*rho)*z4,
        b*h*S*z1+b*g*h*rho*P*z3-b*h*rho*rho*D*z4,
        -b*h*P*z0+b*Q*z1+b*h*rho*rho*D*z3-b*d*h*h*S*z4])
    C1 = sp.Matrix([k*(z3-rho*z4), -b*z4, b*(z2-rho*z3), 0])
    C2 = sp.Matrix([k*z4, 0, -b*(z3-rho*z4), b*(z2-rho*z3)])
    C3 = sp.Matrix([0, 0, z4, rho*z4-z3])
    L = C0.row_join(C1).row_join(C2).row_join(C3)
    frame = sp.Matrix(4, 20, lambda j, n: sp.expand(L[n//5, j]).coeff(data['variables'][n%5]))
    assert all(sp.denom(x) == 1 for x in frame)
    zero(operator*frame.T)
    zero(L[:, 1]-sp.Matrix([(b+1)*(z3-rho*z4), -b*z4,
                           b*(z2-rho*z3), 0]))
    zero(L[:, 2]-sp.Matrix([(b+1)*z4, 0, -b*(z3-rho*z4),
                           b*(z2-rho*z3)]))
    zero(L[:, 3]-sp.Matrix([0, 0, z4, rho*z4-z3]))
    zero(L[:, 0].diff(z2)-sp.Matrix([b*b*h, 0, 0, 0]))
    zero(L[0, 0].subs({z2:0, z3:0, z4:0}, simultaneous=True))
    zero(L[[0, 1, 2], [1, 2, 3]].det()-b*(b+1)*z4**3)
    zero(L.subs(z4, 0)[[0, 2, 3], [1, 2, 3]].det()-b*(b+1)*z3**3)
    on_plane = L.subs({z3:0, z4:0}, simultaneous=True)
    zero(on_plane[[0, 2, 3], [0, 1, 2]].det()-b**4*h*z2**3)
    print('free two monic h!=0: original projective D2/D3 contained in one line PASS', flush=True)
    return dict(original_shape=list(operator.shape),
        original_relation_columns=4, all_original_rows_verified=True,
        relation_coefficients_polynomial_on_entire_parameter_base=True,
        relation_columns_explicit_without_generic_kernel_or_division=True,
        homogeneous_minor_sequence=[str(b*(b+1)*z4**3),
            str(b*(b+1)*z3**3), str(b**4*h*z2**3)],
        D2_containment='z2=z3=z4=0', D3_containment='z2=z3=z4=0',
        units_used=['b', 'b+1', 'h'],
        rho_and_b_squared_plus_b_plus_one_not_inverted=True,
        complete_specialized_R1_or_R2_frame_claimed=False,
        actual_window_mark_bounds=dict(D2=3, D3=3))


def quartics(verbose=False):
    data = source.model()
    operator, powers, denominator, monomials = source.relation_operator(data, 4, False)
    assert operator.shape == (117, 70)
    zero(denominator-source.b**4)
    certificate = {}
    frame, context = polynomial_kernel_flint(operator, data['parameters'],
        certificate=certificate, native=True, verbose=verbose,
        name='free_two_monic_original_I4')
    assert certificate['rank'] == 61 and len(frame) == 9
    print('free two monic: original quartic rank61 and uniform I4>=9 PASS', flush=True)
    return dict(original_shape=list(operator.shape), denominator=str(denominator),
        parameters=list(map(str, data['parameters'])), generic_rank=61,
        generic_kernel_dimension=9, all_original_rows_verified=True,
        uniform_kernel_lower_bound=9, includes_h_zero=True,
        method='rank specialization on the integral full parameter base',
        specialized_generic_frame_independence_claimed=False,
        actual_window_quartic_upper_bound=8)


def verify(verbose=False):
    return dict(linear_h_zero=linear_rank_zero(verbose),
        support_h_nonzero=support(verbose), quartics=quartics(verbose),
        conclusion='all monic free-two H5 parameters and all four-input centres excluded',
        remaining_scope='nonmonic free-two H6 charts retained')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()
    result = verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
