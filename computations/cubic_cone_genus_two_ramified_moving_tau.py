#!/usr/bin/env python3
"""Exact five-input model with moving residual parameter tau.

2026-12-03 / v1.  r=1, tau=T!=0,1, residual roots U/V=0,1 on F_2,
Lambda=<U^2,V^2>, and scalar joint data.  The product-surface roots are
0,T^(-weight); these two fibre coordinates must not be identified.
The construction exhausts the five stated linear input conditions, not
all geometric data and not the conditions for an actual AS window.
Requires SymPy; the comparison with the fixed canonical model also
loads its existing python-flint dependency.  No scratch inputs.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_coefficients as coefficient_model

TAU,LAM=s.symbols('T lambda')


def model(kind='cusp',tau=TAU,parameter=LAM,verify=True):
    if kind not in ('node','cusp'):
        raise ValueError('kind must be node or cusp')
    T,l=map(s.sympify,(tau,parameter))
    if T in (0,1):
        raise ValueError('The distinct finite residual chart requires T!=0,1.')
    t,U,V=coefficient_model.t,coefficient_model.U,coefficient_model.V
    weight,j,target=(1,2,3) if kind=='node' else (2,3,1)
    free=s.symbols('h b0 b%d d0 d%d' % (j,j))
    h,b0,bj,d0,dj=free
    if kind=='node':
        b=b0-((1+l)*b0+bj)*t+bj*t**2+l*b0*t**3
        d=d0-((1/T+l*T**2)*d0+T*dj)*t+dj*t**2+l*d0*t**3
        alpha,scale=1/T-l*(T+1),s.Integer(1)
        constants=(T,(T-1)*(l*T+1)/T,(T-1)*(l*T**2+1)/T,T+1,T)
        columns=[0,3,5,7,9]
    else:
        b=b0+l*b0*t-((1+l)*b0+bj)*t**2+bj*t**3
        d=d0+l*d0*t-((1+l*T)*d0/T**2+T*dj)*t**2+dj*t**3
        alpha,scale=(1+(1+l)*T)/T**2,2*T**2
        constants=(T**2,scale*(T-1)*(alpha+1/T),
                   scale*(T-1)*(alpha*T+1/T),2*T,T**2)
        columns=[0,3,4,7,8]
    A=s.cancel((T-t)*h-(t-1)*b.subs(t,T)/(T-1))
    f=s.expand(A*U**2+b*U*V+t**weight*d*V**2)
    g=[s.factor(s.diff(f,q)) for q in free]
    sections=[{key:value for key in coefficient_model.INPUT_KEYS
               if (value:=s.Poly(poly,t,U,V).coeff_monomial(
                   t**key[1]*U**(2-key[0])*V**key[0]))!=0} for poly in g]
    kappa=[(t-1)*U,(1+t**3)*V if kind=='node' else V,
           t**weight*V,t**(weight+1)*V]
    original=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    bb=sum(original[2+i]*t**i for i in range(4))
    dd=sum(original[6+i]*t**i for i in range(4))
    conditions=[original[2+target]-l*original[2],
                original[6+target]-l*original[6],dd.subs(t,T),
                original[0]+T*original[1]+bb.subs(t,T),bb.subs(t,1)]
    constraints=s.Matrix(conditions).jacobian(original)
    frame=s.Matrix([s.Poly(A,t).nth(i) for i in range(2)]
                   +[s.Poly(b,t).nth(i) for i in range(4)]
                   +[s.Poly(d,t).nth(i) for i in range(4)]).jacobian(free)
    minor=s.factor(constraints[:,columns].det())
    frame_rows=[1,2,2+j,6,6+j]
    frame_minor=s.factor(frame[frame_rows,:].det())
    a,bb,c,dd,e,v=s.symbols('a b c d e v')
    variables=(a,bb,c,dd,e)
    adapted=[g[0],g[4],s.factor(scale*(g[1]+alpha*g[2])),
             s.factor(scale*(g[3]+alpha*g[4])),g[2]]
    constants=tuple(map(s.factor,constants))
    n,rho,sigma,eta,zeta=constants
    F=a*dd**2+bb*c**2
    w=v*(1-n*v)
    H=bb**2*dd*w**2+e*bb*w*(rho*bb-eta*dd)+e**2*(zeta*dd-sigma*bb)
    K=n**2*a**2-a*bb-n*eta*a*e+zeta*e**2
    J=n*rho*a*e-sigma*e**2
    L=(2*n*a-eta*e)*dd+rho*bb*e
    reduced_h=dd*K+bb*J+bb*L*v
    if verify:
        assert s.cancel(minor+T**weight)==0
        assert frame_minor==-1
        assert (constraints*frame).applyfunc(s.cancel).is_zero_matrix
        assert s.cancel(A.subs(t,1)-(T-1)*h)==0
        assert s.cancel(d.subs(t,1)-(T-1)*(alpha*d0-dj))==0
        assert s.cancel(b.subs(t,T)-T**weight*(T-1)*(bj-alpha*b0))==0
        assert s.cancel(s.diff(d,t,dj).subs(t,T)-T**weight)==0
        assert s.cancel(s.diff(f,t,h).subs({t:T,U:1,V:1})+1)==0
        substitution=dict(zip(variables,adapted))
        assert s.factor(F.subs(substitution,simultaneous=True))==0
        assert s.factor(adapted[2]*t**weight*V-adapted[3]*U)==0
        value=H.subs(substitution,simultaneous=True).subs(v,U/(t**weight*V))
        assert s.factor(value)==0
        assert s.cancel(s.rem(s.together(H-reduced_h),v**2+a/bb,v))==0
    return {'kind':kind,'tau':T,'parameter':l,'weight':weight,'free':free,
            'source_variables':(t,U,V),'A':A,'b':b,'d':d,'input':f,
            'inputs':g,'sections':sections,'old_kernel':kappa,
            'constraints':constraints,'coefficient_frame':frame,
            'constraint_columns':columns,'constraint_minor':minor,
            'frame_rows':frame_rows,'frame_minor':frame_minor,
            'variables':variables,'adapted_inputs':adapted,
            'coordinate_alpha':s.factor(alpha),'coordinate_scale':scale,
            'constants':constants,'F3':F,'normalization_variable':v,
            'normalization_h':H,'normalization_h_reduced':reduced_h}


def verify(kind):
    data=model(kind)
    from verify_cubic_cone_genus_two_ramified_scalar import input_chart
    from cubic_cone_genus_two_ramified_quartics import model as fixed_quartics
    fixed_sections,_,_=input_chart(kind,LAM)
    for row,old in zip(data['sections'],fixed_sections):
        for key in row.keys()|old.keys():
            assert s.cancel(row.get(key,0).subs(TAU,2)-old.get(key,0))==0
    old=fixed_quartics(kind,verify=False)
    specialization={TAU:2,LAM:old['parameter']}
    for new,value in zip(data['constants'],old['constants']):
        assert s.simplify(new.subs(specialization)-value)==0
    assert s.simplify(data['coordinate_alpha'].subs(specialization)
                      -old['coordinate_alpha'])==0
    assert s.simplify(data['coordinate_scale'].subs(specialization)
                      -old['coordinate_scale'])==0
    if kind=='node':
        identity=TAU*(LAM**2*TAU-1)-(LAM*TAU+1)*(LAM*TAU-1)
        assert s.expand(identity-(1-TAU))==0
        necessary='lambda^2*T=1'
        rho_statement='rho is nonzero when lambda^2*T=1 and T!=0,1'
        exceptional=[]
    else:
        parameter=(TAU-1)/(2*TAU)
        rho=s.factor(data['constants'][1].subs(LAM,parameter))
        sigma=s.factor(data['constants'][2].subs(LAM,parameter))
        assert s.expand(rho-(TAU-1)*(5*TAU+1))==0
        assert s.expand(sigma-3*TAU*(TAU-1)*(TAU+1))==0
        assert parameter.subs(TAU,-s.Rational(1,5))==3
        necessary='2*lambda=1-1/T'
        rho_statement=str(rho)
        exceptional=[{'tau':'-1/5','lambda':'3','vanishing':'rho'}]
    return {'kind':kind,'constraint_columns':data['constraint_columns'],
            'constraint_minor':str(data['constraint_minor']),
            'frame_rows':data['frame_rows'],'frame_minor':str(data['frame_minor']),
            'ambient_dimension':10,'constraint_rank':5,'input_dimension':5,
            'double_centre_jet_dimension':2,'residual_restriction_dimension':1,
            'coordinate_alpha':str(data['coordinate_alpha']),
            'coordinate_scale':str(data['coordinate_scale']),
            'constants_n_rho_sigma_eta_zeta':[str(q) for q in data['constants']],
            'original_constraints_and_local_values':'PASS',
            'original_F_and_h_identities':'PASS',
            'T2_all_input_coefficients_and_fixed_constants':'PASS',
            'necessary_scalar_equation':necessary,
            'rho_on_necessary_branch':rho_statement,'allowed_rho_exceptions':exceptional}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'date':'2026-12-03','version':1,'results':[verify(kind) for kind in kinds],
            'scope':'Specified scalar subfamily with r=1, finite T!=0,1, '
                    'F_2 residual roots0/1 and Lambda=<U^2,V^2>; no assertion '
                    'of existence, self-duality sufficiency, all-centre exclusion, '
                    'or coverage of all geometric data.'}
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: moving-tau H5, exact original conditions, F/h, and T=2 comparison.')


if __name__=='__main__':
    main()
