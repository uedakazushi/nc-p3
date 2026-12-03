#!/usr/bin/env python3
"""Original terminal jets and Rosenlicht identities for two free branches.

2026-12-03 / v1.  n0=2 or 4, corresponding to equal free chains of
length one or two.  The old nodal slopes x,y satisfy xy(x-y)(x+y)!=0.
This checks local identities and necessary conditions, not the dimension
of a global section space or the existence of an actual window.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s


def zero(value):
    entries = list(value) if isinstance(value,s.MatrixBase) else [value]
    for entry in entries:
        assert s.cancel(entry) == 0, s.factor(entry)


def original_expansions():
    t,U,z,x,y,xi_x,xi_y = s.symbols('t U z x y xi_x xi_y')
    A,A1,B1,C1,B2,C2,B3,C3 = s.symbols('A A1 B1 C1 B2 C2 B3 C3')
    q = (U-x)*(U-y)
    F2,F3 = B2*U+C2,B3*U+C3
    result = {}
    for length in (1,2):
        if length == 1:
            F1 = A1*U**2+B1*U+C1
        else:
            # This is the full quadratic with its leading coefficient A1
            # and the two prescribed first-successor values. No xi is divided.
            F1 = A1*q-A*((xi_x+xi_y)*U-xi_x*y-xi_y*x)
            zero(F1.subs(U,x)+(x-y)*xi_x*A)
            zero(F1.subs(U,y)-(x-y)*xi_y*A)
        f = A*q+t*F1+t*t*F2+t**3*F3
        for root,xi in ((x,xi_x),(y,xi_y)):
            transformed_U = root+t*z if length == 1 else root+xi*t+t*t*z
            weak = s.cancel(f.subs(U,transformed_U)/t**length)
            assert s.denom(weak) == 1
            polynomial = s.Poly(weak,t)
            if length == 1:
                B = F1.subs(U,root)
                C = A*z*z+s.diff(F1,U).subs(U,root)*z+F2.subs(U,root)
            else:
                B = xi*xi*A+xi*s.diff(F1,U).subs(U,root)+F2.subs(U,root)
                C = ((2*xi*A+s.diff(F1,U).subs(U,root))*z
                     +xi*xi*s.diff(F1,U,2).subs(U,root)/2
                     +xi*s.diff(F2,U).subs(U,root)+F3.subs(U,root))
            zero(polynomial.coeff_monomial(1)-(s.diff(q,U).subs(U,root)*A*z+B))
            zero(polynomial.coeff_monomial(t)-C)
            assert s.degree(C,z) == (2 if length == 1 else 1)
            zero(s.diff(transformed_U,z)-t**length)
            # Original u=tU is the common regular parameter along both
            # old nodal branches, with the prescribed nonzero first slope.
            zero(s.Poly(t*transformed_U,t).coeff_monomial(t)-root)
        # Jacobian t^length, squared input weak factor t^(2*length),
        # and original inverse dual t^(-(2-length)) give a double pole.
        zero(t**length/t**(2*length)/t**(2-length)-1/t**2)
        result[str(length)] = dict(
            number_of_simple_centres=2*length,
            original_terminal_constant_and_linear_terms_verified=True,
            first_successor_values_verified=(length == 2),
            next_coefficient_degree=2 if length == 1 else 1,
            original_kernel_u_first_slopes=['x','y'],
            terminal_inverse_dual='R(t) dt wedge dz / t^2',
            no_inversion_of_xi_or_original_input_coefficient=True)
    return result


def jet_and_residue_identities():
    z,w,alpha,c,d,r = s.symbols('z w alpha c d r')
    beta,delta,x,y,a,R0 = s.symbols('beta delta x y a R0', nonzero=True)
    d0,d1,e0,e1 = s.symbols('d0 d1 e0 e1')
    P = s.Matrix(s.symbols('P0:4'))
    Q = s.Matrix(s.symbols('Q0:4'))
    A = s.Matrix([1,0,0,0])
    B = s.Matrix([0,1,0,0])
    plane = s.Matrix([[a,-delta*a*z,c,d]])
    z_y = alpha/delta-beta*z
    z_from_y = (alpha/delta-w)/beta
    Bx = delta*z*A+B
    By = -delta*w*A+alpha*A+beta*B
    zero(By.subs(w,z_y)-beta*Bx)
    result = {}
    for length in (1,2):
        Cx = (A*z*z if length == 1 else s.zeros(4,1))+P*z+Q
        kappa = beta*y/x
        # Before the dual condition, the quadratic A coefficient is
        # automatic and is not counted as an additional joint condition.
        d2 = beta*beta-kappa if length == 1 else s.Integer(0)
        D = (d0+d1*z+d2*z*z)*A+(e0+e1*z)*B
        Cy = (kappa*Cx+D).subs(z,z_from_y)
        zero(Cy.subs(w,z_y)-kappa*Cx-D)
        zero(s.Matrix([s.Poly(entry,w).coeff_monomial(w*w) for entry in Cy])
             -(A if length == 1 else s.zeros(4,1)))
        x_jet = Cx-A*(plane*Cx)[0]/a
        y_jet = Cy.subs(w,z_y)-A*(plane*Cy.subs(w,z_y))[0]/a
        zero(y_jet-kappa*x_jet-(e0+e1*z)*Bx)
        # Therefore the derivatives of projective ratios in the common
        # old-kernel coordinate u agree, after dividing by x and beta*y.
        zero(y_jet/(beta*y)-x_jet/x-(e0+e1*z)*Bx/(beta*y))

        # Leading Rosenlicht condition (test function u=tU).
        leading_x = R0/(delta*a)
        leading_y = -R0/(beta*delta*a)
        zero(x*leading_x+y*leading_y
             -R0*(beta*x-y)/(beta*delta*a))
        # On beta=y/x, all terminal quadratic terms cancel in D.
        dual_Cy = s.simplify(Cy.subs(y,beta*x))
        dual_D = (d0+d1*z)*A+(e0+e1*z)*B
        zero(dual_Cy.subs(w,z_y)-beta*beta*Cx-dual_D)

        # Use the genuine input coordinate g with A(g)=0,B(g)=1.
        # Then gx(0)=1,gy(0)=beta and Fz is +/-delta*a.
        gx_log = Cx[1]
        gy_log = dual_Cy[1].subs(w,z_y)/beta
        Fzx_log = (plane*s.diff(Cx,z))[0]/(delta*a)
        Fzy_log = -(plane*s.diff(dual_Cy,w).subs(w,z_y))[0]/(delta*a)
        zero(gy_log-beta*gx_log-(e0+e1*z)/beta)
        zero(Fzy_log-beta*Fzx_log-(d1-delta*z*e1)/(beta*delta))
        Lx = gx_log+Fzx_log
        Ly = gy_log+Fzy_log
        zero(Ly-beta*Lx-(d1/delta+e0)/beta)
        residue_sum = leading_x*(r-Lx)+leading_y*(r-Ly)
        zero(residue_sum-R0/(beta*beta*delta*a)*
             (d1/delta+e0-beta*(1-beta)*r))
        result[str(length)] = dict(
            value_gluing_matrix=[['-1','0'],['alpha/delta','beta']],
            matching_terminal_coordinate='z_y=alpha/delta-beta*z_x',
            first_jet_weight_before_duality='beta*y/x',
            leading_Rosenlicht_condition='beta*x-y=0',
            first_jet_weight_after_duality='beta^2',
            second_Rosenlicht_condition='d1/delta+e0=beta*(1-beta)*Rprime(0)/R(0)',
            all_vector_and_residue_identities_verified=True,
            extra_value_plus_jet_conditions_per_section=3)
    return result


def verify():
    result = dict(original_expansions=original_expansions(),
        jet_and_residue=jet_and_residue_identities(),
        geometric_unit_factors=['x','y','x-y','x+y','beta'],
        statement='Necessary local conditions for actual windows; two free chains only',
        global_H5_dimension_or_all_parameter_frame_claimed=False,
        satellite_branch_claimed=False)
    print('cusp double joint: both free-chain terminal expansions and bundle factors PASS',flush=True)
    print('value gluing, common-u first jets, leading and simple Rosenlicht identities PASS',flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
