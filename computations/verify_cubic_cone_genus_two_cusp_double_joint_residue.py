#!/usr/bin/env python3
"""Original dual factors and n0=0 tacnode residues at a joint double cusp.

2026-12-03 / v1.  The geometric support argument is in the companion
section.  The uniform inverse-dual formula is verified for n0=0,2,4.
The reciprocal pencil, first-jet condition, and off-diagonal constraint
are proved only for n0=0.  No assertion transports them to later roots.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp


def zero(value):
    values=list(value) if isinstance(value,sp.MatrixBase) else [value]
    for entry in values:
        assert sp.cancel(entry)==0,sp.factor(entry)


def verify():
    t,U,V,s=sp.symbols('t U V s')
    R0,R1,R2=sp.symbols('R0 R1 R2')
    # F2 classes: P=(1,3), H=(2,5), K=(-2,-4).
    zero(2*sp.Matrix([1,3])-sp.Matrix([-2,-4])-2*sp.Matrix([2,5]))
    original_jacobian=sp.Matrix([t,t*U]).jacobian((t,U)).det()
    zero(original_jacobian-t)
    uniform={}
    for n0 in (0,2,4):
        d=2-n0//2
        R=sum((R0,R1,R2)[i]*t**i for i in range(d+1))
        # On F3 the inverse-dual factor has vertical degree three.
        # Pull back U_old=tU and remove the double input base factor t^2.
        old_inverse=t**(1+n0//2)*R
        inverse=sp.cancel(old_inverse*original_jacobian/t**4)
        zero(inverse-R/t**d)
        assert 1+n0//2+d==3
        uniform[str(n0)]=dict(residual_degree=d,inverse_coefficient=str(inverse))

    x,y,b=sp.symbols('x y b')
    a_as_roots=x*y+b*(x+y)
    # eta_C!=0: g=U+b, F=U^2+a-c(U+b).
    leading=x/((x+b)*(x-y))+y/((y+b)*(y-x))
    zero(leading-b/(a_as_roots+b**2))
    # eta_C=0: g=1, and the same leading sum is identically one.
    zero(x/(x-y)+y/(y-x)-1)
    # For the surviving reciprocal pencil x*y=a, the sum vanishes.
    a=sp.symbols('a')
    zero(leading.subs(b,0))

    # Outside K=<A0,B0>, the derivative in the common old coordinate
    # u=tU is A1+B1/U+C1/U^2.  It is invariant under U -> a/U exactly
    # when the two outside-K coefficients vanish.
    A1,B1,C1=sp.symbols('A1 B1 C1')
    difference=(A1+B1/x+C1/x**2)-(A1+B1/y+C1/y**2)
    zero(difference-(y-x)/(x*y)*(B1+(x+y)/(x*y)*C1))

    # Sum of two residues via the sum/product of the quadratic roots.
    AA,BB,CC,ee,ff=sp.symbols('AA BB CC ee ff')
    root_sum=1/((ee*x+ff)*AA*(x-y))+1/((ee*y+ff)*AA*(y-x))
    root_formula=-ee/(ee**2*CC-ee*ff*BB+AA*ff**2)
    zero(root_sum-root_formula.subs({BB:-AA*(x+y),CC:AA*x*y},simultaneous=True))

    L11,L12,L21,L22,p,z,c=sp.symbols('L11 L12 L21 L22 p z c')
    A=1+p*t
    B=-c+(L11-c*L12)*t
    C=a+(L21-c*L22)*t
    F=A*U**2+B*U+C
    g=z*t*U**2+(1+L12*t)*U+L22*t
    linear_e=sp.cancel(1+L12*t-z*t*B/A)
    linear_f=sp.cancel(L22*t-z*t*C/A)
    zero(g-z*t*F/A-(linear_e*U+linear_f))
    S=sp.cancel(-linear_e/(linear_e**2*C-linear_e*linear_f*B+A*linear_f**2))
    zero(S.subs(t,0)+1/a)
    zero(sp.diff(S,t).subs(t,0)-(a*L12+L21)/a**2)
    total_residue=sp.cancel(sp.diff((R0+R1*t)*S,t).subs(t,0))
    zero(total_residue-(R0*(a*L12+L21)-a*R1)/a**2)
    zero(total_residue.subs(L21,a*R1/R0-a*L12))

    # Homogeneous residual factors preserve smooth infinite mothers.
    rho1,rho2,rho=sp.symbols('rho1 rho2 rho')
    two_mothers=(s-rho1*t)*(s-rho2*t)
    one_mother=(s-rho*t)**2
    zero(two_mothers.subs({s:1,t:0},simultaneous=True)-1)
    zero(one_mother.subs({s:1,t:0},simultaneous=True)-1)
    zero(sp.diff(two_mothers.subs(s,1),t).subs(t,0)+rho1+rho2)
    zero(sp.diff(one_mother.subs(s,1),t).subs(t,0)+2*rho)

    # Transport the original pencil and first-jet equations by U_old=sigma U.
    sigma=sp.symbols('sigma')
    A0,B0=sp.symbols('A0 B0')
    J0=sp.Matrix([A0,B0])
    L=sp.Matrix([[L11,L12],[L21,L22]])
    J1=L*J0
    new_J0=sp.diag(sigma**2,sigma)*J0
    new_J1=sp.diag(sigma,1)*J1
    new_L=sp.diag(sigma,1)*L*sp.diag(sigma**(-2),sigma**(-1))
    zero(new_J1-new_L*new_J0)
    new_a=a/sigma**2
    zero(new_a*new_L[0,1]+new_L[1,0]-(a*L12+L21)/sigma**2)
    raw=(A0+A1*t)*U**2+(B0+J1[0]*t)*U*V+(a*A0+J1[1]*t)*V**2
    transformed=sp.expand(raw.subs(U,sigma*U))
    expected=(new_J0[0]+sigma**2*A1*t)*U**2 \
        +(new_J0[1]+new_J1[0]*t)*U*V+(new_a*new_J0[0]+new_J1[1]*t)*V**2
    zero(transformed-expected)
    kernel=sp.Matrix([t*U,V,t**2*V,t**3*V])
    zero(kernel.subs(U,sigma*U)-sp.diag(sigma,1,1,1)*kernel)

    print('cusp joint double centre: uniform inverse dual and n0=0 reciprocal pencil/jet/residues PASS',flush=True)
    return dict(uniform_inverse_dual=uniform,
        n0_zero_leading_pencil_obstruction=dict(constant_chart='b/(a+b^2)',mixed_chart=1),
        n0_zero_necessary_pencil='<U^2+a*V^2,U*V>, a!=0',
        n0_zero_terminal_pair='J0=(A0,B0), J1=(B1,C1)',
        n0_zero_first_jet='J1=L*J0; A1 remains free',
        residue_sum_zero_order='-1/a',
        residue_sum_linear_coefficient='(a*L12+L21)/a^2',
        necessary_off_diagonal='a*L12+L21=a*R1/R0',
        normalized_a_one_conditions=dict(two_mothers='L12+L21=-(rho1+rho2)',
            one_mother='L12+L21=-2*rho'),
        smooth_infinite_residual_mothers_retained=True,
        original_pencil_jet_and_old_kernel_scaling_verified=True,
        n0_two_and_four_jet_conditions_not_asserted=True,
        geometric_support_and_Rosenlicht_hypotheses_in_manuscript=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
