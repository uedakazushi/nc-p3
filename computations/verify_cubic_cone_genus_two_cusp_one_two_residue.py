#!/usr/bin/env python3
"""Original finite-duality residues for cuspidal j=1,d=2, chain (3,1).

2026-12-03 / v1.  All assertions are exact symbolic identities.  The
geometric determination of the actual dual divisor is proved in the
corresponding manuscript section.  In particular rho=0 is treated in the
original t=1 homogeneous chart, not by specializing a finite-mother
formula whose denominators contain rho.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_one_two as source


def zero(value):
    source.zero(value)


def verify():
    t,U,V=source.t,source.U,source.V
    rho,gamma,lam=source.rho,source.gamma,source.lam
    h,k,ell,m=source.j11,source.j12,source.j21,source.j22
    z,q,Uq,shear,sigma=sp.symbols('z q Uq shear sigma')
    P=sp.Matrix([1,3]);H=sp.Matrix([2,5]);K=sp.Matrix([-2,-4])
    zero(2*P-K-2*H)
    eta=t/(1-rho*t)

    # The original chain ideal is (U-gamma*t^2,t^3).
    terminal_jacobian=sp.Matrix([t,gamma*t**2+t**3*z]).jacobian((t,z)).det()
    terminal_eta=sp.cancel(eta*terminal_jacobian/t**6)
    zero(terminal_jacobian-t**3)
    zero(terminal_eta-1/(t**2*(1-rho*t)))

    # Generic plane and nonzero input first jets in the original frame.
    b,c,z0,bg,cg=sp.symbols('b c z0 bg cg')
    F=b*z+c+t*((h*b+k*c)*z+ell*b+m*c)
    g=bg*z+cg+t*((h*bg+k*cg)*z+ell*bg+m*cg)
    z1=k*z0**2+(m-h)*z0-ell
    substitutions={c:-b*z0,z:z0+z1*t}
    plane=sp.expand(F.subs(substitutions,simultaneous=True))
    zero(plane.coeff(t,0));zero(plane.coeff(t,1))
    along_g=sp.expand(g.subs(z,z0+z1*t))
    g0=along_g.coeff(t,0);g1=along_g.coeff(t,1)
    zero(g1-(k*z0+m)*g0)
    along_Fz=sp.expand(sp.diff(F,z).subs(c,-b*z0))
    zero(along_Fz-b*(1+t*(h-k*z0)))
    normalized_dual=1/((1-rho*t)*(g0+t*g1)*along_Fz)
    residue=sp.cancel(sp.diff(normalized_dual,t).subs(t,0))
    zero(residue-(rho-h-m)/(b*g0))
    zero(residue.subs(m,rho-h))

    # Conversely, descent of an arbitrary terminal section to k[[t^2,t^3]]
    # recovers exactly the same two first-jet equations, including J0=0.
    beta,chi,delta,epsilon=sp.symbols('beta chi delta epsilon')
    descent_defect=delta*z0+epsilon+z1*beta-(k*z0+m)*(beta*z0+chi)
    zero(descent_defect-((delta-h*beta-k*chi)*z0+epsilon-ell*beta-m*chi))

    # Use q=s/t, Uq=U/t^2 from the outset at q0=[rho:1].
    # H and P change frames by q^5 and q^3; the inverse-dual factor is q^4.
    q0_jacobian=sp.Matrix([1/q,Uq/q**2]).jacobian((q,Uq)).det()
    q0_eta=sp.cancel(eta.subs(t,1/q)*q0_jacobian*q**4)
    zero(q0_jacobian+q**(-4))
    zero(q0_eta+1/(q-rho))
    zero(q0_eta.subs(q,rho+z)+1/z)
    # This second chart has a regular formula at rho=0 as well.
    zero(q0_eta.subs(rho,0)+1/q)
    zero((q-rho)*q0_eta+1)

    # The two old-node branches cannot descend for eta_C != 0.
    x,y,pencil_b=sp.symbols('x y pencil_b')
    pencil_a=x*y+pencil_b*(x+y)
    residue_sum=1/((x+pencil_b)*(x-y))+1/((y+pencil_b)*(y-x))
    zero(residue_sum+1/(pencil_a+pencil_b**2))

    # Reconstruct the original H5 afresh, and transport all seven original
    # coefficient conditions by the allowed old-kernel-preserving shear.
    data=source.model('mixed',verify=True)
    changed_inputs=[sp.expand(f.subs(U,U+shear*t**2*V)) for f in data['inputs']]
    changed_frame=sp.Matrix.hstack(*[source.coefficients(f) for f in changed_inputs])
    change_parameters={gamma:gamma-shear,source.eta_A:source.eta_A-2*shear}
    changed_constraints=data['constraints'].subs(change_parameters,simultaneous=True)
    zero(changed_constraints*changed_frame)
    old_kernel=sp.Matrix(data['old_kernel'])
    kernel_shear=sp.eye(4)
    kernel_shear[0,2]=shear;kernel_shear[0,3]=-rho*shear
    zero(old_kernel.subs(U,U+shear*t**2*V)-kernel_shear*old_kernel)
    zero(kernel_shear.det()-1)
    zero((source.eta_A-2*shear).subs(shear,source.eta_A/2))

    raw=data['raw_variables']
    terminal_change={gamma:gamma-shear}
    for f,changed in zip(data['inputs'],changed_inputs):
        before=dict(zip(raw,source.coefficients(f)))
        after=dict(zip(raw,source.coefficients(changed)))
        for name in ('terminal_jet','first_terminal_jet'):
            original=data[name].subs(before,simultaneous=True)
            transported=data[name].subs(terminal_change,simultaneous=True).subs(after,simultaneous=True)
            zero(transported-original)
        old_q0=source.q0_evaluate(f)
        new_q0=source.q0_evaluate(changed)
        zero(new_q0[0]-old_q0[0])
        zero(new_q0[1]-old_q0[1]-2*shear*old_q0[0])
        zero(new_q0[2]-old_q0[2]-shear*old_q0[1]-shear**2*old_q0[0])

    # Constant fibre scaling preserves the centered ramified pencil and
    # conjugates the terminal first jet.  No nonzero matrix entry is used
    # until the optional normalization k=1 is selected.
    reduced=source.reduced_model(verify=True)
    scaled_inputs=[sp.expand(f.subs(U,sigma*U)) for f in reduced['inputs']]
    scaled_frame=sp.Matrix.hstack(*[source.coefficients(f) for f in scaled_inputs])
    scaling={gamma:gamma/sigma,lam:sigma*lam,k:sigma*k,ell:ell/sigma}
    scaled_constraints=reduced['constraints'].subs(scaling,simultaneous=True)
    zero(scaled_constraints*scaled_frame)
    kernel_scaling=sp.diag(sigma,1,1,1)
    zero(old_kernel.subs(U,sigma*U)-kernel_scaling*old_kernel)
    for f,changed in zip(reduced['inputs'],scaled_inputs):
        before=dict(zip(raw,source.coefficients(f)))
        after=dict(zip(raw,source.coefficients(changed)))
        for name in ('terminal_jet','first_terminal_jet'):
            original=data[name].subs(before,simultaneous=True)
            transported=data[name].subs({gamma:gamma/sigma},simultaneous=True).subs(after,simultaneous=True)
            zero(transported-sp.diag(sigma,1)*original)
    zero((sigma*k).subs(sigma,1/k)-1)

    print('cusp j=1,d=2: original trace, both mother charts, pencil and transformations PASS',flush=True)
    return dict(
        original_chain='(U-gamma*t^2,t^3)',dual_factor='(s-rho*t)/t',
        F2_dual_line_bundle_class=[0,0],terminal_jacobian='t^3',
        terminal_inverse_dual='dt wedge dz/(t^2*(1-rho*t))',
        cusp_residue_coefficient='rho-j11-j22',necessary_trace='rho',
        inverse_cusp_descent_recovers_both_terminal_equations=True,
        q0_inverse_dual='-dz wedge dUq/z',
        q0_infinite_mother_rho_zero_retained=True,
        unramified_pencil_residue_sum='-1/(a+b^2)',
        ramification_forces_eta_C_zero=True,
        centering=dict(shear='U_old=U+c*t^2*V',choice='c=eta_A/2',
            gamma_change='gamma-c',joint_matrix_unchanged=True,
            complete_original_H5_transported=True,old_kernel_transported=True),
        fibre_scaling=dict(gamma='gamma/sigma',lam='sigma*lambda',
            joint_conjugation='diag(sigma,1)',complete_original_H5_transported=True),
        no_specialization_of_j_one_d_one_residue_formula=True,
        geometric_dual_divisor_argument_in_manuscript=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
