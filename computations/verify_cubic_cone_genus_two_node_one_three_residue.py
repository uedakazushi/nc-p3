#!/usr/bin/env python3
"""Original finite-duality residues in the nodal (1,3) profile.

2026-12-03 / v1. The geometric determination of the rational dual factor
is proved in the corresponding section. This verifier checks its divisor
class, both terminal Jacobians and input-frame factors, the infinity sign,
the gluing residue formula, the unramified-pencil obstruction, and the
old-kernel-preserving centering of the remaining ramified pencil.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source


def zero(value):
    source.zero(value)


def verify():
    t, U, V = source.t, source.U, source.V
    r, alpha, beta = source.r, source.alpha, source.beta
    w, u, z, v_inf = sp.symbols('w u z v_inf')
    # Classes on F2, ordered as (negative section, fibre).
    P = sp.Matrix([1, 3]); H = sp.Matrix([2, 5]); K = sp.Matrix([-2, -4])
    zero(2*P-K-2*H)
    eta_coefficient = t/(t-r)

    separate_jacobian = sp.Matrix([t, alpha*t+t**2*w]).jacobian((t, w)).det()
    separate_pulled = sp.cancel(eta_coefficient*separate_jacobian/t**4)
    zero(separate_jacobian-t**2)
    zero(separate_pulled-1/(t*(t-r)))
    separate_residue = sp.cancel(t*separate_pulled).subs(t, 0)
    zero(separate_residue+1/r)

    chain_t = u**2*(beta+u*w)
    chain_jacobian = sp.Matrix([chain_t, u]).jacobian((u, w)).det()
    chain_pulled = sp.cancel(eta_coefficient.subs(t, chain_t)*chain_jacobian/u**6)
    zero(chain_jacobian+u**3)
    zero(chain_pulled+(beta+u*w)/(u*(chain_t-r)))
    chain_residue = sp.cancel(u*chain_pulled).subs(u, 0)
    zero(chain_residue-beta/r)

    # F2 infinity: H has transition z^5, P has transition z^3.
    infinity_jacobian = sp.Matrix([1/z, v_inf/z**2]).jacobian((z, v_inf)).det()
    infinity_eta = sp.cancel(eta_coefficient.subs(t, 1/z)*infinity_jacobian*z**4)
    zero(infinity_eta+1/(1-r*z))
    # Blow up the simple point v_inf=0; one input exceptional factor z.
    infinity_terminal = sp.cancel(infinity_eta*z/z**2)
    infinity_residue = sp.cancel(z*infinity_terminal).subs(z, 0)
    zero(infinity_residue+1)

    g11, g12, g21, g22 = source.g11, source.g12, source.g21, source.g22
    determinant = g11*g22-g12*g21
    B, C, hB, hC = sp.symbols('B C hB hC')
    denominator = g12*w+g22
    mobius = (g11*w+g21)/denominator
    lower_F = B*mobius+C
    upper_F = (g11*B+g12*C)*w+g21*B+g22*C
    lower_h = hB*mobius+hC
    upper_h = (g11*hB+g12*hC)*w+g21*hB+g22*hC
    zero(upper_F-denominator*lower_F)
    zero(upper_h-denominator*lower_h)
    zero(sp.diff(upper_F, w).subs(C, -B*mobius)-determinant*B/denominator)
    zero(separate_residue+infinity_residue/(-r))
    zero(chain_residue+infinity_residue/(r/beta))

    # At r the transverse simple-pole coefficient is r, independent of U.
    zero(sp.cancel((t-r)*eta_coefficient).subs(t, r)-r)
    x, y, b = sp.symbols('x y b')
    pencil_a = x*y+b*(x+y)
    residue_sum = 1/((x+b)*(x-y))+1/((y+b)*(y-x))
    zero(residue_sum+1/(pencil_a+b**2))

    # Center the ramified pencil by U_old=U+c*t*V.
    c = sp.symbols('c')
    G = sp.Matrix([[g11, g12], [g21, g22]])
    upper_shear = sp.Matrix([[1, 0], [c, 1]])
    centered = {}
    for pattern in ('separate', 'chain'):
        data = source.model(pattern, 'mixed')
        lower_shear = (sp.eye(2) if pattern == 'separate'
                       else sp.Matrix([[1, 0], [-2*c*beta**2, 1]]))
        new_G = upper_shear*G*lower_shear.inv()
        substitution = {g11: new_G[0, 0], g12: new_G[0, 1],
                        g21: new_G[1, 0], g22: new_G[1, 1],
                        source.eta_A: source.eta_A-2*c*r}
        if pattern == 'separate':
            substitution[alpha] = alpha-c
        transformed_inputs = [sp.cancel(f.subs(U, U+c*t*V)) for f in data['inputs']]
        transformed_frame = sp.Matrix.hstack(*[source.coefficients(f) for f in transformed_inputs])
        transformed_constraints = data['constraints'].subs(substitution, simultaneous=True)
        zero(transformed_constraints*transformed_frame)
        zero(new_G.det()-G.det())
        zero((source.eta_A-2*c*r).subs(c, source.eta_A/(2*r)))
        kernel_matrix = sp.eye(4)
        kernel_matrix[0, 2] = -c*r; kernel_matrix[0, 3] = c
        old_kernel = sp.Matrix(data['old_kernel'])
        zero(old_kernel.subs(U, U+c*t*V)-kernel_matrix*old_kernel)
        zero(kernel_matrix.det()-1)
        centered[pattern] = dict(upper_shear=str(upper_shear),
            lower_shear=str(lower_shear), original_H5_transported=True,
            old_kernel_transported=True, determinant_unchanged=True)

    print('node (1,3): original dual residues and ramified-pencil centering PASS', flush=True)
    return dict(dual_factor='(t-r)/t', inverse_coefficient='t/(t-r)',
        F2_dual_line_bundle_class=[0, 0],
        terminal_residues={'separate': '-1/r', 'chain': 'beta/r', 'infinity': '-1'},
        necessary_joint_determinants={'separate': '-r', 'chain': 'r/beta'},
        unramified_pencil_residue_sum='-1/(a+b^2)',
        ramification_forces_eta_C_zero=True,
        ramified_pencil_centering='c=eta_A/(2*r)', centering=centered,
        no_specialization_of_one_one_residue_formula=True,
        geometric_dual_divisor_argument_in_manuscript=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = verify()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n')
