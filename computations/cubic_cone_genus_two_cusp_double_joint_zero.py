#!/usr/bin/env python3
"""Original cuspidal common-double-centre model with n0=0.

2026-12-03 / v1.  Reciprocal pencil <U^2+V^2,UV> at the old double
centre.  All seven residual charts are constructed from the original
twelve F2 coefficients.  Smooth infinite mothers are rho=0 or tau=0.
The only inversions are geometric chart units explicitly listed below.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

from cubic_cone_genus_two_attached_general import relation_operator, unit_on_chart

t,U,V,s = sp.symbols('t U V s')
rho,tau = sp.symbols('rho tau')
j11,j12,j21,j22 = sp.symbols('j11 j12 j21 j22')
b1,c1,b2,c2 = sp.symbols('b1 c1 b2 c2')
qb,qc,qdb,qdc,qda = sp.symbols('qb qc qdb qdc qda')
point,beta,gamma = sp.symbols('point beta gamma')
Y = sp.symbols('a b c d e')
CHARTS = (('split','monic'),('split','linear'),('split','square_infinity'),
          ('two_chains','monic'),('two_chains','linear'),
          ('one_chain','finite'),('one_chain','infinity'))


def zero(value):
    entries = list(value) if isinstance(value,sp.MatrixBase) else [value]
    for entry in entries:
        assert sp.cancel(entry) == 0, sp.factor(entry)


def coefficients(f):
    poly = sp.Poly(f,t,U,V)
    return sp.Matrix([poly.coeff_monomial(t**i*U**2) for i in range(2)]
        +[poly.coeff_monomial(t**i*U*V) for i in range(4)]
        +[poly.coeff_monomial(t**i*V**2) for i in range(6)])


def homogeneous_coefficients(vector):
    return sp.Matrix([sum(vector[i]*s**(1-i)*t**i for i in range(2)),
        sum(vector[2+i]*s**(3-i)*t**i for i in range(4)),
        sum(vector[6+i]*s**(5-i)*t**i for i in range(6))])


def evaluate(vector,mother,order=0):
    homogeneous = homogeneous_coefficients(vector)
    return homogeneous.applyfunc(lambda f:
        sp.diff(f.subs(t,1),s,order).subs(s,mother))


def unit_determinant(matrix,units):
    """Exact elimination using only the declared chart units."""
    M = matrix.copy()
    determinant = sp.Integer(1)
    pivots = []
    for k in range(M.rows):
        candidates = [(sp.count_ops(M[i,j]),i,j) for i in range(k,M.rows)
                      for j in range(k,M.cols) if M[i,j] != 0]
        candidates.sort()
        chosen = None
        for _,i,j in candidates:
            if unit_on_chart(M[i,j],units):
                chosen=(i,j);break
        assert chosen is not None, (k,units)
        i,j=chosen
        if i!=k:M.row_swap(i,k);determinant=-determinant
        if j!=k:M.col_swap(j,k);determinant=-determinant
        pivot=sp.factor(M[k,k]);pivots.append(pivot)
        determinant=sp.cancel(determinant*pivot)
        for i in range(k+1,M.rows):
            if M[i,k]==0:continue
            multiplier=sp.cancel(M[i,k]/pivot)
            for j in range(k+1,M.cols):
                if M[k,j]!=0:M[i,j]=sp.cancel(M[i,j]-multiplier*M[k,j])
            M[i,k]=0
    determinant=sp.factor(determinant)
    assert unit_on_chart(determinant,units)
    return determinant,pivots


def model(pattern='split',chart='monic',verify=True):
    """Five sections with an arbitrary tacnode terminal matrix.

    split: distinct rho,tau; first root factor monic, second factor in
      monic / linear / square_infinity strata.
    two_chains: one mother, distinct proper roots and two transverse
      length-two chains; monic, or one proper root on the negative section.
    one_chain: one mother, length-four fibre-tangent chain; finite proper
      point, or the negative-section point. beta is nonzero.
    """
    if (pattern,chart) not in CHARTS:raise ValueError((pattern,chart))
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,B3,C0,C1,C2,C3,C4,C5=raw
    raw_vector=sp.Matrix(raw)
    initial_conditions=[C0-A0,B1-j11*A0-j12*B0,C1-j21*A0-j22*B0]
    rvalue=evaluate(raw_vector,rho)
    rderivative=evaluate(raw_vector,rho,1)
    z=sp.symbols('z0:5')
    units=[]

    if pattern=='split':
        units=[rho-tau]
        qfirst=sp.Matrix([1,b1,c1])
        qsecond=(sp.Matrix([1,b2,c2]) if chart=='monic' else
                 sp.Matrix([0,1,c2]) if chart=='linear' else sp.Matrix([0,0,1]))
        second_pivot=0 if chart=='monic' else 1 if chart=='linear' else 2
        tvalue=evaluate(raw_vector,tau)
        residual=[rvalue[1]-b1*rvalue[0],rvalue[2]-c1*rvalue[0]]
        residual += [tvalue[i]-qsecond[i]*tvalue[second_pivot]
                     for i in range(3) if i!=second_pivot]
        free_functions=sp.Matrix([rvalue[0],tvalue[second_pivot],B0,C2,C3])
        aa0=(z[0]-qsecond[0]*z[1])/(rho-tau)
        aa1=z[0]-rho*aa0
        bb0,cc2,cc3=z[2:]
        bb1=j11*aa0+j12*bb0
        cc0=aa0;cc1=j21*aa0+j22*bb0
        br=qfirst[1]*z[0]-bb0*rho**3-bb1*rho**2
        bt=qsecond[1]*z[1]-bb0*tau**3-bb1*tau**2
        bb2=(br-bt)/(rho-tau);bb3=br-rho*bb2
        cr=qfirst[2]*z[0]-cc0*rho**5-cc1*rho**4-cc2*rho**3-cc3*rho**2
        ct=qsecond[2]*z[1]-cc0*tau**5-cc1*tau**4-cc2*tau**3-cc3*tau**2
        cc4=(cr-ct)/(rho-tau);cc5=cr-rho*cc4
        extra=dict(first_factor=qfirst,second_factor=qsecond,
                   residual_mothers=(rho,tau),residual_factor=(s-rho*t)*(s-tau*t))
    else:
        if pattern=='two_chains' and chart=='monic':
            units=[qb**2-4*qc]
            residual=[rvalue[1]-qb*rvalue[0],rvalue[2]-qc*rvalue[0],
                rderivative[1]-qb*A0-qdb*rvalue[0],
                rderivative[2]-qc*A0-qdc*rvalue[0]]
            free_functions=sp.Matrix([A0,A1,B0,C2,C3])
            aa0,aa1,bb0,cc2,cc3=z
            amplitude=rho*aa0+aa1
            bv,cv=qb*amplitude,qc*amplitude
            bd,cd=qb*aa0+qdb*amplitude,qc*aa0+qdc*amplitude
            extra=dict(root_factor=sp.Matrix([1,qb,qc]),
                       root_first_jet=sp.Matrix([0,qdb,qdc]))
        elif pattern=='two_chains':
            # qda!=0 is precisely avoidance of a second centre on E.
            units=[qda]
            residual=[rvalue[0],rvalue[2]-qc*rvalue[1],
                A0-qda*rvalue[1],
                rderivative[2]-qc*rderivative[1]-qdc*rvalue[1]]
            free_functions=sp.Matrix([rvalue[1],rderivative[1],B0,C2,C3])
            aa0=qda*z[0];aa1=-rho*aa0
            bb0,cc2,cc3=z[2:]
            bv,bd=z[:2];cv=qc*z[0];cd=qc*z[1]+qdc*z[0]
            extra=dict(root_factor=sp.Matrix([0,1,qc]),
                       root_first_jet=sp.Matrix([qda,0,qdc]))
        elif chart=='finite':
            units=[beta]
            f0=point**2*rvalue[0]+point*rvalue[1]+rvalue[2]
            f0prime=2*point*rvalue[0]+rvalue[1]
            f1=point**2*A0+point*rderivative[1]+rderivative[2]
            f1prime=2*point*A0+rderivative[1]
            residual=[f0,f0prime,rvalue[0]+beta*f1,beta*f1prime+gamma*f1]
            free_functions=sp.Matrix([A0,A1,B0,C2,C3])
            aa0,aa1,bb0,cc2,cc3=z
            amplitude=rho*aa0+aa1
            bv,cv=-2*point*amplitude,point**2*amplitude
            bd=-2*point*aa0+gamma*amplitude/beta**2
            cd=point**2*aa0-point*gamma*amplitude/beta**2-amplitude/beta
            extra=dict(proper_fibre_point=point,
                       local_ideal='(x-beta*w^2-gamma*w^3,w^4), w=U/V-point')
        else:
            units=[beta]
            residual=[rvalue[0],rvalue[1],rvalue[2]+beta*A0,
                      beta*rderivative[1]+gamma*A0]
            free_functions=sp.Matrix([rvalue[2],rderivative[2],B0,C2,C3])
            aa0=-z[0]/beta;aa1=rho*z[0]/beta
            bb0,cc2,cc3=z[2:]
            bv=sp.Integer(0);bd=gamma*z[0]/beta**2;cv,cd=z[:2]
            extra=dict(proper_fibre_point='negative section',
                       local_ideal='(x-beta*w^2-gamma*w^3,w^4), w=V/U')
        bb1=j11*aa0+j12*bb0
        cc0=aa0;cc1=j21*aa0+j22*bb0
        bb2=bd-3*bb0*rho**2-2*bb1*rho
        bb3=bv-rho*bd+2*bb0*rho**3+bb1*rho**2
        cc4=cd-5*cc0*rho**4-4*cc1*rho**3-3*cc2*rho**2-2*cc3*rho
        cc5=cv-rho*cd+4*cc0*rho**5+3*cc1*rho**4+2*cc2*rho**3+cc3*rho**2
        extra.update(residual_mothers=(rho,),residual_factor=(s-rho*t)**2)

    values=sp.Matrix([aa0,aa1,bb0,bb1,bb2,bb3,cc0,cc1,cc2,cc3,cc4,cc5])
    values=values.applyfunc(sp.cancel)
    frame=values.jacobian(z).applyfunc(sp.cancel)
    monomials=sp.Matrix([U**2,t*U**2]+[t**i*U*V for i in range(4)]
                        +[t**i*V**2 for i in range(6)])
    inputs=[sp.expand((monomials.T*frame[:,i])[0]) for i in range(5)]
    constraints=sp.Matrix(initial_conditions+residual).jacobian(raw)
    free_matrix=free_functions.jacobian(raw)
    joint=sp.Matrix([[j11,j12],[j21,j22]])
    old_kernel=[t*U,V,t**2*V,t**3*V]
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))-{t,U,V},
                            key=sp.default_sort_key))
    determinant=None;pivots=None
    if verify:
        zero(constraints*frame)
        zero(free_matrix*frame-sp.eye(5))
        determinant,pivots=unit_determinant(constraints.col_join(free_matrix),units)
        assert any(unit_on_chart(frame[[0,2],[i,j]].det(),units)
            for i in range(5) for j in range(i))
        for f in inputs:
            cf=coefficients(f)
            zero(cf[6]-cf[0])
            zero(sp.Matrix([cf[3],cf[7]])-joint*sp.Matrix([cf[0],cf[2]]))
            # Undo U_old=tU and division by t^2 at the common double centre.
            old_u=sp.symbols('U_old')
            old=sp.cancel(t**2*f.subs(U,old_u/t))
            local=sp.Poly(old.subs(V,1),t,old_u)
            assert all(sum(mon)>=2 for mon in local.monoms())
            initial=sum(coefficient*t**mon[0]*old_u**mon[1]
                for mon,coefficient in local.terms() if sum(mon)==2)
            zero(initial-(cf[0]*(old_u**2+t**2)+cf[2]*old_u*t))
        if pattern=='one_chain':
            x,w=sp.symbols('x w')
            for f in inputs:
                h=homogeneous_coefficients(coefficients(f))
                local=(h[0]*U**2+h[1]*U*V+h[2]*V**2).subs(
                    {s:rho+x,t:1},simultaneous=True)
                substitution={x:beta*w**2+gamma*w**3,
                              U:point+w if chart=='finite' else sp.Integer(1),
                              V:sp.Integer(1) if chart=='finite' else w}
                pull=sp.Poly(sp.expand(local.subs(substitution,simultaneous=True)),w)
                zero(sp.Matrix([pull.coeff_monomial(w**i) for i in range(4)]))

    return dict(kind='cusp_double_joint_zero',pattern=pattern,chart=chart,
        variables=Y,source_variables=(t,U,V),parameters=parameters,
        unit_factors=tuple(units),inputs=inputs,old_kernel=old_kernel,
        raw_variables=raw,raw_coefficients=raw_vector,
        constraints=constraints,coefficient_frame=frame,
        free_functions=free_functions,free_matrix=free_matrix,
        augmented_determinant=determinant,unit_pivots=pivots,
        joint_matrix=joint,quadratic_pencil=[U**2+V**2,U*V],
        terminal_pair=sp.Matrix([A0,B0]),first_terminal_pair=sp.Matrix([B1,C1]),
        **extra)


def reduced_model(pattern='split',chart='monic',verify=True):
    """Impose the separately proved off-diagonal residue condition."""
    data=model(pattern,chart,verify=verify)
    residue_slope=-(rho+tau) if pattern=='split' else -2*rho
    substitution={j21:residue_slope-j12}
    data['inputs']=[sp.expand(f.subs(substitution)) for f in data['inputs']]
    for key in ('constraints','coefficient_frame','joint_matrix'):
        data[key]=data[key].subs(substitution).applyfunc(sp.cancel)
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
                                   -{t,U,V},key=sp.default_sort_key))
    data['residue_slope']=residue_slope
    data['parameter_substitution']=substitution
    if verify:
        zero(data['joint_matrix'][0,1]+data['joint_matrix'][1,0]-residue_slope)
        zero(data['constraints']*data['coefficient_frame'])
        zero(data['free_matrix']*data['coefficient_frame']-sp.eye(5))
    return data


def verify_tacnode_first_jet():
    """Independent reciprocal involution identity at the double centre."""
    z,aa,R,S,T=sp.symbols('z aa R S T')
    # The quotient first jet h/z^2 is invariant under z -> aa/z exactly when
    # S,T belong to the value plane: the kernel condition is S=T=0.
    # For a vanishing-value section h=R*z^2+S*z+T, g0=z and x_old=t*z.
    h=R*z**2+S*z+T
    difference=sp.factor(h/z**2-h.subs(z,aa/z)/(aa/z)**2)
    zero(difference-(aa-z**2)*(S*aa*z+T*(aa+z**2))/(aa**2*z**2))


def verify_all():
    result={}
    verify_tacnode_first_jet()
    for pattern,chart in CHARTS:
        data=reduced_model(pattern,chart)
        key=pattern+'_'+chart
        result[key]=dict(dimension=5,
            unit_factors=list(map(str,data['unit_factors'])),
            augmented_determinant=str(data['augmented_determinant']),
            free_frame_identity=True,original_conditions_verified=True,
            reciprocal_double_initial_pencil=True,
            residue_slope=str(data['residue_slope']),
            smooth_infinite_mothers_retained=True,
            parameter_count=len(data['parameters']))
        print(key,'original twelve coefficients -> H5, all chart units PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--pattern',choices=('split','two_chains','one_chain'))
    parser.add_argument('--chart')
    args=parser.parse_args()
    if args.pattern:
        data=reduced_model(args.pattern,args.chart or 'monic')
        result=dict(pattern=args.pattern,chart=args.chart,
                    augmented_determinant=str(data['augmented_determinant']))
        print(result,flush=True)
    else:result=verify_all()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
