#!/usr/bin/env python3
"""Original (2,5)-cusp jets and residues: two satellite successors.

2026-12-03 / v1.  This is the n0=2 satellite branch only.  It keeps the
nonzero tangent a, the smooth residual mother rho=0, and the restriction
rank-drop h=0,r=-rho.  It certifies seven sections before imposing the
two residual-centre conditions, not a uniform five-section conclusion.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp


t,U,V=sp.symbols('t U V')
a,p,q,r,h,ell,m,rho=sp.symbols('a p q r h ell m rho')


def zero(value):
    values=list(value) if isinstance(value,sp.MatrixBase) else [value]
    for f in values:
        assert sp.cancel(f)==0,sp.factor(f)


def coefficients(f):
    f=sp.Poly(f,t,U,V)
    return sp.Matrix([f.coeff_monomial(t**i*U**2) for i in range(2)]
        +[f.coeff_monomial(t**i*U*V) for i in range(4)]
        +[f.coeff_monomial(t**i*V**2) for i in range(6)])


def seven_model():
    """The exact seven-dimensional space after both local residues."""
    A,B,E,B3,C3,C4,C5=free=sp.symbols('A B E B3 C3 C4 C5')
    m_value=h*p+r/a-p/a**2+rho/a
    Ac=A+(r*A+h*B)*t
    Bc=-2*a*A+((p-2*a*r)*A+(1/a-2*a*h)*B)*t \
        +(ell*A+m_value*B+2*E/a)*t**2+B3*t**3
    Cc=a**2*A+((a**2*r-a*p)*A+a**2*h*B)*t \
        +(-a*ell*A-a*m_value*B-E)*t**2+C3*t**3+C4*t**4+C5*t**5
    universal=sp.expand(Ac*U**2+Bc*U*V+Cc*V**2)
    inputs=[sp.expand(sp.diff(universal,z)) for z in free]
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,B3,C0,C1,C2,C3,C4,C5=raw
    Bvalue=a**2*A1+a*B1+C1
    Dvalue=2*a*A1+B1
    Evalue=a*B2+C2
    constraints=sp.Matrix([B0+2*a*A0,C0-a**2*A0,
        Dvalue-p*A0-Bvalue/a,A1-r*A0-h*Bvalue,
        B2-2*Evalue/a-ell*A0-m_value*Bvalue]).jacobian(raw)
    frame=sp.Matrix.hstack(*map(coefficients,inputs))
    change=sp.eye(12)
    change[7,1]=a**2;change[7,3]=a
    change[8,4]=a
    free_rows=[0,7,8,5,9,10,11]
    pivots=[i for i in range(12) if i not in free_rows]
    zero(change.det()-1);zero(constraints*frame)
    zero((change*frame)[free_rows,:]-sp.eye(7))
    determinant=sp.factor((constraints*change.inv())[:,pivots].det())
    assert determinant in (sp.Integer(1),sp.Integer(-1))
    evaluation=sp.Matrix.hstack(*[sp.Matrix([
        sum(coefficients(f)[i]*rho**(1-i) for i in range(2)),
        sum(coefficients(f)[2+i]*rho**(3-i) for i in range(4)),
        sum(coefficients(f)[6+i]*rho**(5-i) for i in range(6))]) for f in inputs])
    zero(evaluation[0,:]-sp.Matrix([[rho+r,h,0,0,0,0,0]]))
    zero(evaluation[:,[3,6]]-sp.Matrix([[0,0],[1,0],[0,1]]))
    return dict(inputs=inputs,source_variables=(t,U,V),parameters=(a,p,r,h,ell,rho),
        unit_factors=(a,),raw_variables=raw,constraints=constraints,frame=frame,
        coefficient_change=change,free_rows=free_rows,pivots=pivots,
        constraint_minor=determinant,residual_evaluation=evaluation,m_value=m_value)


def verify():
    w,z,z0,E,H,R0,R1=sp.symbols('w z z0 E H R0 R1')
    A0,A1,B1,C1,B2,C2,B3,C3=sp.symbols('A0 A1 B1 C1 B2 C2 B3 C3')
    F1=A1*U**2+B1*U+C1;F2=B2*U+C2;F3=B3*U+C3
    f=A0*(U-a)**2+t*F1+t**2*F2+t**3*F3
    weak=sp.cancel(f.subs({t:w**2*z,U:a+w},simultaneous=True)/w**2)
    B=F1.subs(U,a);D=sp.diff(F1,U).subs(U,a)
    E2=F2.subs(U,a)
    expected=[A0+z*B,z*D,z*A1+z**2*E2,z**2*B2]
    for i,target in enumerate(expected):
        zero(sp.expand(weak).coeff(w,i)-target)
    jac=sp.Matrix([w**2*z,a+w]).jacobian((w,z)).det()
    zero(jac+w**2)
    zero((R0+R1*w**2*z)/(w**2*z)*jac/w**4
        +(R0+R1*w**2*z)/(w**4*z))

    # First and third gap conditions of k[[zeta^2,zeta^5]].
    z1=z0*(p*z0-q)
    nu=1/a+z1/z0
    Ar,Er,Tr=sp.symbols('Ar Er Tr')
    ratio2=z0*Ar+z0**2*Er
    ratio3=z1*Ar+2*z0*z1*Er+z0**2*Tr-p*z0*ratio2
    zero(ratio3-nu*ratio2-(-z0*Ar/a+z0**2*(Tr-p*Ar-(q+1/a)*Er)))
    # Test-function plane and nonzero input; E and H are arbitrary values
    # of F2(a) on these two sections and cancel from both residue tests.
    DF=-p*z0+q;AF=-r*z0+h;TF=(q+1/a)*E-ell*z0+m
    plane=z-z0+w*z*DF+w**2*(z*AF+z**2*E)+w**3*z**2*TF
    input_g=1+w*z*p+w**2*(z*r+z**2*H)+w**3*z**2*((q+1/a)*H+ell)
    zjets=[z0]
    for i in range(1,4):
        partial=sum(zjets[j]*w**j for j in range(len(zjets)))
        zjets.append(-sp.expand(plane.subs(z,partial)).coeff(w,i))
    zseries=sum(zjets[j]*w**j for j in range(4))
    def jets(expr):
        poly=sp.Poly(sp.expand(expr.subs(z,zseries)),w)
        return [sp.expand(poly.coeff_monomial(w**i)) for i in range(4)]
    def mul(X,Y):
        return [sp.expand(sum(X[j]*Y[i-j] for j in range(i+1))) for i in range(4)]
    def inverse(X):
        result=[1/X[0]]
        for i in range(1,4):
            result.append(sp.cancel(-sum(X[j]*result[i-j] for j in range(1,i+1))/X[0]))
        return result
    fz=jets(sp.diff(plane,z));gg=jets(input_g)
    numerator=[R0,0,R1*z0,R1*zjets[1]]
    u_residue=mul(mul([a,1,0,0],numerator),inverse(mul(gg,fz)))[1]
    zero(u_residue-R0*(1-a*q))
    residue=mul(numerator,inverse(mul(zjets,mul(gg,fz))))[3]
    zero(residue.subs(q,1/a)
         -(R0*a**2*h*p-R0*a**2*m+R0*a*r-R0*p-R1*a)/a**2)
    zero(residue.subs({q:1/a,m:h*p+r/a-p/a**2-R1/(a*R0)},simultaneous=True))

    data=seven_model()
    old_u=sp.symbols('old_u')
    old=[sp.cancel(t**2*f.subs(U,old_u/t)).subs(V,1) for f in data['inputs']]
    q2=(old_u-a*t)**2
    initial2=lambda f:sum(k*old_u**ij[0]*t**ij[1]
        for ij,k in sp.Poly(f,old_u,t).terms() if sum(ij)==2)
    initial3=lambda f:sum(k*old_u**ij[0]*t**ij[1]
        for ij,k in sp.Poly(f,old_u,t).terms() if sum(ij)==3)
    zero(initial2(old[0])-q2)
    zero(initial2(old[1]))
    zero(initial3(old[1])-h*t*q2-t**2*old_u/a)
    # The cubic initial form is coprime to the repeated tangent q2.
    zero((t**2*old_u/a).subs(old_u,a*t)-t**3)
    print('cusp double satellite n0=2: original 3-jets, both residues, uniform H7 and rank-drop PASS',flush=True)
    return dict(scope='n0=2 satellite only; old cusp and graph (2,5)-cusp',
        terminal='t=w^2*z,U=a+w',a_nonzero=True,
        inverse_dual='-R(w^2*z)/(w^4*z) dw wedge dz',
        gap_conditions=['D in <A,B>','A1 in <A,B>',
            'B2-(q+1/a)*F2(a) in <A,B>'],
        first_residue='q=1/a',
        second_residue='m=h*p+r/a-p/a^2-R1/(a*R0)',
        residual_mother='R=1-rho*t, rho=0 allowed',
        uniform_seven_sections=True,constraint_minor=str(data['constraint_minor']),
        free_coefficient_minor=1,local_CI_initial_degrees=[2,3],
        residual_evaluation_ranks=dict(general=3,closed=2),
        exact_rank_drop='h=0,r=-rho',
        uniform_H5_after_residual_centres_not_asserted=True,
        n0_four_satellite_not_asserted=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
