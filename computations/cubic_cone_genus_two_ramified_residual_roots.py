#!/usr/bin/env python3
"""All residual-root shifts in the specified ramified scalar family.

2026-12-03 / v1.  r=1, Lambda=<U^2,V^2>, residual F_2 roots J,J+1 at
finite tau=T!=0,1.  The necessary scalar locus is imposed: node
T=lambda^-2, lambda!=0,+/-1; cusp lambda=(T-1)/(2T).  The construction
retains J=-1/2.  Exact H5, common cubic/quartic relations and the entire
cubic-relation-space stratification are proved.  This does not prove
realizability, a uniform source-fibre bound, a noncyclic support bound,
all-centre exclusion, four-window compatibility or all-degree AS.
Requires SymPy and the existing moving-tau coefficient constructor.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_tau import model as tau_model, TAU, LAM
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel

ROOT_SHIFT=s.symbols('J')


def model(kind='cusp',verify=True):
    if kind not in ('node','cusp'):raise ValueError('kind must be node or cusp')
    p=TAU if kind=='cusp' else LAM
    T=TAU if kind=='cusp' else LAM**-2
    parameter=(T-1)/(2*T) if kind=='cusp' else LAM
    data=tau_model(kind,T,parameter,verify=False)
    J=ROOT_SHIFT;m=2*J+1;jprod=J*(J+1)
    t,U,V=data['source_variables'];eps=data['weight'];n=T**eps
    gs=data['adapted_inputs'][:4]+[-n*(t-1)*U**2+m*t**eps*(t-1)*U*V
                                  -(T-1)*jprod*t**(2*eps)*V**2/n]
    a,b,c,d,e=data['variables'];v=data['normalization_variable']
    n,rho,sigma,eta,zeta=data['constants']
    aa=a-jprod*b/n**2;ee=e-jprod*b/n
    ell=n*rho*aa-sigma*ee
    K=n*n*aa*aa-m*m*a*b-n*eta*aa*ee+zeta*ee*ee
    B=(2*n*aa-eta*ee)*d+rho*b*ee
    H=d*K+b*ee*ell+b*m*B*v
    F=a*d*d+b*c*c
    quartics=[d*d*K+b*d*ee*ell+b*c*m*B,
              c*d*K+b*c*ee*ell-a*d*m*B,
              c*c*K-a*d*ee*ell-a*c*m*B,
              -ell*(d*K+b*ee*ell)-m*m*rho*a*b*B
                         +m*b*c*(rho*K-ell*(2*n*aa-eta*ee))]
    old=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=old[0]+old[1]*t
    bb=sum(old[2+i]*t**i for i in range(4));dd=sum(old[6+i]*t**i for i in range(4))
    target=3 if kind=='node' else 1
    conditions=[old[2+target]-parameter*old[2],old[6+target]-parameter*old[6],
                bb.subs(t,1),bb.subs(t,T)+m*A.subs(t,T),n*dd.subs(t,T)-jprod*A.subs(t,T)]
    constraints=s.Matrix(conditions).jacobian(old)
    columns=[3,4,5,7,9] if kind=='node' else [3,4,5,7,8]
    constraint_minor=s.factor(constraints[:,columns].det())
    frame_rows=[(0,2,0),(1,2,0),(0,1,1),(eps,0,2),(2*eps+1,0,2)]
    frame=s.Matrix([[s.Poly(g,t,U,V).coeff_monomial(t**r*U**u*V**w)
                    for g in gs] for r,u,w in frame_rows])
    frame_minor=s.factor(frame.det())
    if verify:
        sub=dict(zip(data['variables'],gs))
        for g in gs:
            poly=s.Poly(g,t,U,V)
            coefficients=[poly.coeff_monomial(t**i*U**2) for i in range(2)]
            coefficients += [poly.coeff_monomial(t**i*U*V) for i in range(4)]
            coefficients += [poly.coeff_monomial(t**(eps+i)*V**2) for i in range(4)]
            assert (constraints*s.Matrix(coefficients)).applyfunc(s.factor).is_zero_matrix
        assert s.factor(constraint_minor)!=0 and not constraint_minor.has(J)
        assert s.factor(frame_minor)!=0 and not frame_minor.has(J)
        assert s.factor(F.subs(sub,simultaneous=True))==0
        assert s.factor(H.subs(sub,simultaneous=True).subs(v,U/(t**eps*V)))==0
        for q in quartics:assert s.factor(q.subs(sub,simultaneous=True))==0
        assert all(s.factor(new.subs(J,0)-old)==0 for new,old in zip(gs,data['adapted_inputs']))
    excluded=p*(p-1)*(p+1) if kind=='node' else p*(p-1)
    return {**data,'inputs_J':gs,'root_shift':J,'parameter_symbol':p,'excluded':excluded,
            'root_constraints':constraints,'constraint_columns':columns,
            'constraint_minor':constraint_minor,'input_frame_rows':frame_rows,
            'input_frame_minor':frame_minor,'F_J':F,'H_J':H,'quartics_J':quartics,
            'A_J':aa,'E_J':ee,'K_J':K,'ell_J':ell,'B_J':B}


def cubic_operator(data):
    inputs=data['inputs_J'];source=data['source_variables']
    triples=list(combinations_with_replacement(range(5),3))
    polynomials=[];monomials=set()
    for triple in triples:
        poly=s.Poly(s.expand(s.prod(inputs[j] for j in triple)),*source)
        polynomials.append(poly.as_dict());monomials.update(poly.monoms())
    monomials=sorted(monomials)
    matrix=s.Matrix([[poly.get(m,0) for poly in polynomials] for m in monomials])
    denominator=s.lcm([s.denom(q) for q in matrix])
    p=data['parameter_symbol'];excluded=data['excluded']
    for factor,_ in s.factor_list(denominator,p)[1]:
        assert s.rem(excluded,factor,p)==0
    return (denominator*matrix).applyfunc(s.cancel),triples


def checked_kernel(matrix,parameters):
    certificate={}
    frame=polynomial_kernel(matrix,parameters,certificate=certificate)
    selected=matrix.extract(certificate['rows'],certificate['columns'])
    actual=selected.to_DM().convert_to(s.QQ.poly_ring(*parameters)).det()
    assert s.expand(actual.as_expr()-certificate['determinant'])==0
    return frame,certificate


def coefficient_vector(poly,variables,triples):
    poly=s.Poly(s.expand(poly),*variables)
    return s.Matrix([poly.coeff_monomial(s.prod(variables[j] for j in triple)) for triple in triples])


def verify(kind):
    data=model(kind);p=data['parameter_symbol'];J=data['root_shift'];Y=data['variables']
    a,b,c,d,e=Y;v=data['normalization_variable'];excluded=data['excluded']
    A,triples=cubic_operator(data)
    frame,certificate=checked_kernel(A,(p,J))
    assert certificate['rank']==34 and frame.shape==(1,35)
    F=data['F_J'];vf=coefficient_vector(F,Y,triples)
    assert (A*vf).applyfunc(s.cancel).is_zero_matrix
    if kind=='node':
        expected=-p**137*(2*J+1)**2*(p-1)**19*(p+1)**20
    else:
        expected=-549755813888*p**332*(2*J+1)**2*(p-1)**19*(5*p+1)
    assert s.expand(certificate['determinant']-expected)==0
    branches=[]
    for label,substitution,parameters in ([('symmetric_roots',{J:-s.Rational(1,2)},(p,))]
            +([('rho_zero',{p:-s.Rational(1,5)},(J,))] if kind=='cusp' else [])):
        specialized=A.subs(substitution).applyfunc(s.cancel)
        # Only nonzero rational row factors are removed in the fixed-tau branch.
        # No polynomial in J is divided out.
        if label=='rho_zero':
            for i in range(specialized.rows):
                coeffs=[q for entry in specialized.row(i) for q in s.Poly(entry,J).all_coeffs() if q]
                if coeffs:
                    denominator=s.ilcm(1,*[q.q for q in coeffs])
                    integers=[int(q*denominator) for q in coeffs]
                    content=s.igcd(0,*integers)
                    specialized[i,:]*=s.Rational(denominator,content)
        branch_frame,branch_certificate=checked_kernel(specialized,parameters)
        assert branch_certificate['rank']==33 and branch_frame.rows==2
        branch_minor=s.factor(branch_certificate['determinant'])
        if label=='symmetric_roots':
            for factor,_ in s.factor_list(branch_minor,p)[1]:
                assert s.rem(excluded,factor,p)==0
            extra=s.cancel(data['H_J'].subs(substitution))
            assert not extra.has(v)
        else:
            assert not branch_minor.has(J)
            m=2*J+1;aa=data['A_J'];ee=data['E_J'];n,rho,sigma,eta,zeta=data['constants']
            extra=(d*data['K_J']+b*ee*data['ell_J']+m*b*c*(2*n*aa-eta*ee)).subs(substitution)
        extra=s.cancel(extra)
        original_specialized=A.subs(substitution)
        ve=coefficient_vector(extra,Y,triples)
        assert (original_specialized*ve).applyfunc(s.cancel).is_zero_matrix
        # Its a^2*d coefficient is n^2, while F has no such monomial.
        assert s.cancel(s.Poly(extra,*Y).coeff_monomial(a*a*d)-data['constants'][0].subs(substitution)**2)==0
        branches.append({'branch':label,'rank':33,'kernel_dimension':2,
                         'minor':str(branch_minor),'all_branch_parameters':'PASS',
                         'extra_cubic_original_identity':'PASS'})
    return {'kind':kind,'constraint_minor':str(data['constraint_minor']),
            'input_frame_minor':str(data['input_frame_minor']),
            'all_root_shifts_including_minus_half':'PASS',
            'all_original_constraints_F_H_quartics':'PASS',
            'generic_rank':34,'generic_kernel_dimension':1,
            'generic_kernel_generator':str(F),'generic_minor':str(s.factor(certificate['determinant'])),
            'exceptional_branches':branches,
            'conclusion':('Cubic input ideal dimension is one off 2J+1=0, and two on it.' if kind=='node'
                else 'Cubic input ideal dimension is one off (2J+1)(5T+1)=0, and two on its entire union, including the intersection.'),
            'limits':'No general-J source-fibre bound, noncyclic support bound, all-centre exclusion or AS assertion.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'date':'2026-12-03','version':1,'results':[verify(k) for k in kinds]}
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all residual-root shifts H5 and complete cubic-relation stratification.')

if __name__=='__main__':main()
