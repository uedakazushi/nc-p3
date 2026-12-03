#!/usr/bin/env python3
"""Raw third jets, two residues and uniform H5 for the n0=4 satellite.

2026-12-03 / v1.  Every identity is over the original coefficient ring;
only a and beta are units.  In particular gamma and all joint entries may
vanish.  The proof that these conditions cover the geometric branch is
in the accompanying main section, not inferred from a numerical sample.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_satellite_four as source

zero=source.zero


def verify():
    a,b,c=source.a,source.beta,source.gamma
    t,U,V=source.t,source.U,source.V
    w,z,z0=sp.symbols('w z z0')
    B,A1,E,B2,F,B3=sp.symbols('B A1 E B2 F B3')
    T=-c**2*B/b+b*A1+b**2*E
    D=-c*B/b
    raw=-b*B*(U-a)**2+t*(B+D*(U-a)+A1*(U-a)**2) \
        +t**2*(E+B2*(U-a))+t**3*(F+B3*(U-a))
    old_t=w**2*(b+c*w+w**2*z)
    weak=sp.cancel(raw.subs({t:old_t,U:a+w},simultaneous=True)/w**4)
    p0=c*A1+2*b*c*E+b**2*B2
    ucoef=A1+2*b*E
    q0=c**2*E+2*b*c*B2+b**3*F
    vcoef=2*c*E+2*b*B2
    s0=c**2*B2+3*b**2*c*F+b**3*B3
    expected=[B*z+T,D*z+p0,ucoef*z+q0,vcoef*z+s0]
    for i,value in enumerate(expected):zero(sp.expand(weak).coeff(w,i)-value)
    jac=sp.Matrix([old_t,a+w]).jacobian((w,z)).det()
    zero(jac+w**4)
    zero(jac/w**8+1/w**4)

    # Eliminate the two gap degrees before imposing either residue.
    pp,qq,Uk,Qk,Vk,Sk=sp.symbols('pp qq Uk Qk Vk Sk')
    z1=(qq+c/b)*z0-pp
    k=1/a+c/b
    ratio2=Uk*z0+Qk
    ratio3=Vk*z0+Sk+z1*Uk-qq*ratio2
    zero(ratio3-k*ratio2-
        ((Vk-Uk/a)*z0+Sk-pp*Uk-(qq+k)*Qk))
    zero(vcoef-(2*p0/b-2*c*T/b**2-2*c**3*B/b**3))

    # Independent plane and nonzero-coordinate evaluations of the raw
    # coefficients.  Both values of F remain algebraically independent.
    r,h,ell,nu=source.r,source.h,source.ell,source.nu
    mu,pi,FF,FG=sp.symbols('mu pi FF FG')
    def raw_jets(Bvalue,Tvalue,Fvalue):
        aval=r*Bvalue+h*Tvalue
        eval_=(Tvalue+c**2*Bvalue/b-b*aval)/b**2
        sub={B:Bvalue,A1:aval,E:eval_,B2:ell*Bvalue+mu*Tvalue,
             F:Fvalue,B3:2*Fvalue/a+nu*Bvalue+pi*Tvalue}
        return [sp.expand(value.subs(sub,simultaneous=True)) for value in expected]
    f=raw_jets(1,-z0,FF);g=raw_jets(0,1,FG)
    zjets=[z0]
    for i in range(1,4):
        # Each displayed coefficient is affine in z; no expansion beyond
        # the third jet is needed.
        zi=sp.expand(f[i].subs(z,z0))
        zi+=sum(sp.diff(f[j],z)*zjets[i-j] for j in range(1,i))
        zjets.append(sp.expand(-zi))
    def evaluated(jets):
        return [sp.expand(jets[i].subs(z,z0)+
            sum(sp.diff(jets[j],z)*zjets[i-j] for j in range(i)))
            for i in range(4)]
    def mul(left,right):
        return [sp.expand(sum(left[j]*right[i-j] for j in range(i+1)))
                for i in range(4)]
    def inverse(vals):
        answer=[1/vals[0]]
        for i in range(1,4):
            answer.append(sp.cancel(-sum(vals[j]*answer[i-j]
                for j in range(1,i+1))/vals[0]))
        return answer
    zero(sp.Matrix(evaluated(f)))
    fz=evaluated([sp.diff(entry,z) for entry in f])
    gg=evaluated(g)
    inv=inverse(mul(gg,fz))
    u2=a*b;u3=b+a*c
    u_residue=sp.factor(u2*inv[1]+u3)
    zero(u_residue-b*(1+a*c*h-a*b**2*mu))
    mu_value=(c*h+1/a)/b**2
    zero(u_residue.subs(mu,mu_value))
    residue=sp.factor(inv[3].subs(mu,mu_value))
    target=-(b**3*pi+r/a-c*r*h+b**2*ell*h-2*c**2*h/(a*b)
             +1/a**3+c/(a**2*b))
    zero(residue-target)
    data=source.model()
    zero(residue.subs(pi,data['pi']))
    zero(data['mu']-mu_value)

    # An arbitrary weak-transform section, after subtracting actual
    # inputs to set B=T=0, has A0=D=0 and E=-A1/b.  The first gap gives
    # B2=c*A1/b^2.  The remaining third-gap polynomial has a unit leading
    # coefficient in z0 and recovers exactly the same full joint.
    xi,psi,omega=sp.symbols('xi psi omega')
    unknown={B:0,A1:xi,E:-xi/b,B2:c*xi/b**2,F:psi,B3:omega}
    uj=[sp.expand(entry.subs(unknown,simultaneous=True)) for entry in expected]
    zero(uj[0]);zero(uj[1])
    actual_p=b**2*ell-c*r+2*c**3/b**2
    actual_q=1/a+2*c/b
    actual_z1=(actual_q+c/b)*z0-actual_p
    unknown_gap=sp.expand(uj[3].subs(z,z0)+actual_z1*sp.diff(uj[2],z)
                         -(actual_q+k)*uj[2].subs(z,z0))
    zero(unknown_gap-(xi*z0/a+xi*(b**2*ell-c*r-2*c**2/(a*b))
                      +b**3*(omega-2*psi/a)))
    zero(unknown_gap.subs({xi:0,omega:2*psi/a},simultaneous=True))

    # The original proper base ideal has intersection multiplicity eight.
    # Removing the cubic multiple of its quadratic generator gives a
    # quartic with nonzero value b^{-2} along the repeated tangent.
    old_u=sp.symbols('old_u')
    old=[sp.expand(sp.cancel(t**2*f.subs(U,old_u/t)).subs(V,1))
         for f in data['inputs']]
    def initial(f,degree):
        return sp.expand(sum(coef*old_u**powers[0]*t**powers[1]
            for powers,coef in sp.Poly(f,old_u,t).terms()
            if sum(powers)==degree))
    zero(initial(old[0],2)+b*(old_u-a*t)**2)
    zero(initial(old[1],3)-h*t*(old_u-a*t)**2)
    corrected=sp.expand(old[1]+h*t*old[0]/b)
    zero(initial(corrected,3))
    zero(initial(corrected,4).subs(old_u,a*t)-t**4/b**2)
    for f in old[2:]:
        for degree in range(5):zero(initial(f,degree))

    print('satellite n0=4: original third jets, both residues and uniform H5 PASS',flush=True)
    return dict(scope='n0=4 satellite then two free successors',
        geometric_units=['a','beta'],terminal_chart=data['terminal_chart'],
        inverse_dual='-dw wedge dz/w^4',
        first_residue='beta^2*mu-gamma*h=1/a',
        second_residue='beta^3*pi+r/a-gamma*r*h+beta^2*ell*h-2*gamma^2*h/(a*beta)+1/a^3+gamma/(a^2*beta)=0',
        unrestricted_joint_parameters=['r','h','ell','nu'],
        uniform_five_sections=True,
        original_augmented_determinant=str(data['augmented_determinant']),
        original_free_coordinates=['B','T','F','C4','C5'],
        local_CI_initial_degrees=[2,4],local_base_length=8,
        full_unknown_section_third_gap_verified=True,
        original_coefficient_identities=True,numerical_samples_used=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
