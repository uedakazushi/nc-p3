#!/usr/bin/env python3
"""Raw normalization, full sigma descent and local CI for two free chains.

2026-12-03 / v1.  Rebuild the original five-section source and all seven
conditions.  Independently verify the permitted root normalization, the
unknown-section jet difference, and the original (2,4) base ideal.  The
conditional End theorem uses the manuscript's graph and S2 argument.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_four as source

zero=source.common.zero


def verify():
    data=source.model()
    b,g,xi,eta,r,h,ell=source.b,source.g,source.xi,source.eta,source.r,source.h,source.ell
    t,U,V=source.t,source.U,source.V
    delta=1-b
    determinant=sp.factor(data['constraints'].col_join(data['free_matrix']).det())
    zero(determinant-b*(b-1)**2)
    zero(data['constraints']*data['coefficient_frame'])
    zero(data['free_matrix']*data['coefficient_frame']-sp.eye(5))

    # U_old=x U normalizes two nonzero roots x,y to 1,b=y/x,
    # with second-centre coordinates divided by x.  It preserves the
    # whole twelve-coefficient input space and the fixed old kernel.
    x,y,xi_old,eta_old,z_old,A=sp.symbols('x y xi_old eta_old z_old A')
    old_q=A*(U-x)*(U-y)
    zero(old_q.subs(U,x*U)-x**2*A*(U-1)*(U-y/x))
    kernel=sp.Matrix(data['old_kernel'])
    zero(kernel.subs(U,x*U)-sp.diag(x,1,1,1)*kernel)
    monomials=[U**2,t*U**2]+[t**i*U*V for i in range(4)]+[t**i*V**2 for i in range(6)]
    normalization=sp.Matrix.hstack(*[source.common.coefficients(f.subs(U,x*U)) for f in monomials])
    zero(normalization.det()-x**8)
    for root,shift in ((x,xi_old),(y,eta_old)):
        zero(x*(root/x+(shift/x)*t+t**2*z_old/x)
             -(root+shift*t+t**2*z_old))

    # Raw unknown section after subtracting actual inputs to make A=Bx=0.
    # Value gluing also makes By=0, hence these exact first two t-coefficients.
    z,zx,A1,B3,C3=sp.symbols('z zx A1 B3 C3')
    q=(U-1)*(U-b)
    F1=A1*q
    F2=A1*(-(xi+eta)*U+eta+b*xi)
    F3=B3*U+C3
    zero(xi*sp.diff(F1,U).subs(U,1)+F2.subs(U,1))
    zero(eta*sp.diff(F1,U).subs(U,b)+F2.subs(U,b))
    def C(root,shift):
        return sp.diff(F1,U).subs(U,root)*z+shift**2*A1 \
            +shift*sp.diff(F2,U)+F3.subs(U,root)
    unknown_difference=sp.expand(C(b,eta).subs(z,g-b*z)-b*b*C(1,xi))
    expected=delta*(b*delta*A1*z-(g+(1+b)*xi*eta)*A1
                     +b*B3+(1+b)*C3)
    zero(unknown_difference-expected)
    assert sp.factor(sp.diff(unknown_difference,z))==b*(b-1)**2*A1
    zero(unknown_difference.subs({A1:0,B3:-(1+b)*C3/b},simultaneous=True))
    # Value recovery itself is independent of the moving plane parameter.
    As,Bx,By=sp.symbols('As Bx By')
    zero((-delta*(g-b*zx)*As+By)-b*(delta*zx*As+Bx)
         -(By-delta*g*As-b*Bx))

    # The actual two independent coefficient directions A,B generate the
    # full proper base ideal: a quadratic and a corrected quartic.
    old_u=sp.symbols('old_u')
    old=[sp.expand(sp.cancel(t**2*f.subs(U,old_u/t)).subs(V,1))
         for f in data['inputs']]
    def initial(f,degree):
        return sp.expand(sum(coef*old_u**powers[0]*t**powers[1]
            for powers,coef in sp.Poly(f,old_u,t).terms()
            if sum(powers)==degree))
    old_q=(old_u-t)*(old_u-b*t)
    zero(initial(old[0],2)-old_q)
    zero(initial(old[1],3)-h*t*old_q)
    corrected=sp.expand(old[1]-h*t*old[0])
    zero(initial(corrected,3))
    fourth=initial(corrected,4)
    zero(fourth.subs(old_u,t)-t**4)
    zero(fourth.subs(old_u,b*t)-b*t**4)
    for f in old[2:]:
        for degree in range(5):zero(initial(f,degree))

    print('free n0=4: allowed normalization, original H5, all sigma jets and local CI(2,4) PASS',flush=True)
    return dict(scope='two length-two free chains over the common double centre',
        original_source_certificate=data['certificate'],
        geometric_units=['b','b-1','b+1'],
        allowed_root_scaling='U_old=x*U; old kernel matrix diag(x,1,1,1)',
        original_scaling_determinant='x^8',
        original_augmented_determinant=str(determinant),
        full_unknown_value_and_first_jet_verified=True,
        unknown_jet_difference='(1-b)*(b*(1-b)*A1*z-(g+(1+b)*xi*eta)*A1+b*B3+(1+b)*C3)',
        local_CI_initial_degrees=[2,4],local_base_length=8,
        all_zero_second_centres_and_h_zero_retained=True,
        End_statement='Conditional on an actual window; graph identification and S2 extension are proved in the manuscript',
        numerical_samples_used=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
