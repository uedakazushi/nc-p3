#!/usr/bin/env python3
"""All-parameter five quartics on a smooth quadric for DOUBLE infinity.

2026-12-03 / v1. Node r*tau*(r-tau)!=0, all u,w; cusp r=1,
tau*(tau-1)!=0, all u,v. The explicit relation is A*E+B*C-D^2=0.
Coefficient minors -r^21*tau^7 and tau^15 make the five polynomial
annihilators independent on the WHOLE parameter base. In the cusp,
exact polynomial quotients restore v=0; no generic kernel dimension is
specialized. No stored kernels, samples, finite fields, or pickle files.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_nontriangular_double_infinite_source import model


def original_quartic_operator(data):
    src=data['source_variables'];params=data['parameters'];kind=data['kind']
    ground=s.QQ.poly_ring(*params)
    denominator=s.lcm([s.denom(c) for g in data['inputs']
                       for c in s.Poly(g,*src).coeffs()])
    assert source.unit_on_chart(denominator,kind)
    inputs=[s.Poly(s.expand(g*denominator),*src,domain=ground) for g in data['inputs']]
    powers=list(combinations_with_replacement(range(5),4));products=[];monomials=set()
    for indices in powers:
        f=s.Poly(1,*src,domain=ground)
        for i in indices:f*=inputs[i]
        products.append(f.as_dict());monomials.update(f.monoms())
    monomials=sorted(monomials)
    operator=s.Matrix([[f.get(mon,0) for f in products] for mon in monomials])
    return operator,powers,monomials,denominator,ground


def universal_quartics(kind):
    data=model(kind);O,powers,source_monomials,den,ground=original_quartic_operator(data)
    certificate={}
    basis=polynomial_kernel(O,data['parameters'],certificate=certificate,
                            row_priority=[mon[1] for mon in source_monomials])
    assert O.shape==(97,70) and certificate['rank']==65 and basis.shape==(5,70)
    r,tau,u,v,w=source.r,source.tau,source.u,source.v,source.w
    if kind=='node':
        free_columns=[43,44,49,59,69]
        free_coordinates=[r**4*tau**2,r**2*tau**2*w**2,r**4*tau,r**4,r**2]
    else:
        free_columns=[50,52,61,62,63]
        free_coordinates=[2*tau**5*v,2*tau**4*v,2*tau**6*v**2,2*tau**5*v**2,tau**2]
    assert certificate['free_columns']==free_columns
    assert all(s.expand(x-y)==0 for x,y in zip(certificate['free_coordinates'],free_coordinates))
    Y=data['variables'];monomials=[s.prod(Y[i] for i in indices) for indices in powers]
    F=[s.Poly(sum(basis[j,k]*mon for k,mon in enumerate(monomials)),*Y,domain=ground)
       for j in range(5)]
    if kind=='node':
        lam=r-tau*u*w
        P=[F[0]-F[4].mul_ground(w*lam**2),F[4],F[1].mul_ground(r**4),
           F[2]+F[4].mul_ground(w**2*lam),F[3]-F[4].mul_ground(w**3)]
        columns=[8,23,24,31,53];expected_minor=-r**21*tau**7
    else:
        p=tau*u-tau+1;k0=tau*u+1;kp=tau*u+tau+1
        A=(F[3].mul_ground(kp)-F[2]-F[1].mul_ground(tau**2*v)).mul_ground(s.Rational(1,2))
        B=F[1].mul_ground(tau)
        # Exact coefficientwise division in QQ[tau,u,v], not localization at v.
        C=(F[1].mul_ground(tau**2*v)+F[2]-F[3].mul_ground(p)
           +F[4].mul_ground(4*tau**2*v**2*k0*kp)).exquo_ground(2*tau**3*v**2)
        D=(F[0]+F[1].mul_ground(p)+F[4].mul_ground(2*tau**2*v**2*kp)).exquo_ground(2*tau*v)
        P=[A,B,C,D,F[4]]
        columns=[8,23,24,31,54];expected_minor=tau**15
    frame=s.Matrix([[p.coeff_monomial(mon) for mon in monomials] for p in P])
    assert (O.to_DM().convert_to(ground)*frame.T.to_DM().convert_to(ground)).is_zero_matrix
    minor=frame[:,columns].to_DM().convert_to(ground).det().as_expr()
    assert s.expand(minor-expected_minor)==0
    assert (P[0]*P[4]+P[1]*P[2]-P[3]**2).is_zero
    target=s.symbols('A B C D E')
    assert s.hessian(target[0]*target[4]+target[1]*target[2]-target[3]**2,target).det()==-2
    return {'data':data,'quartics':P,'operator':O,'frame':frame,
            'input_denominator':str(s.factor(den)),
            'certificate':certificate,'columns':columns,'minor':str(s.factor(minor)),
            'selected_monomials':[str(monomials[i]) for i in columns]}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();records=[]
    for kind in ('node','cusp'):
        result=universal_quartics(kind)
        records.append({'kind':kind,'scope':'two residual roots at infinity; g12=1',
            'parameter_base':('r*tau*(r-tau)!=0; all u,w' if kind=='node'
                              else 'r=1; tau*(tau-1)!=0; all u,v including v=0'),
            'input_denominator':result['input_denominator'],
            'generic_operator_shape':[97,70],'generic_rank':65,
            'generic_free_columns':result['certificate']['free_columns'],
            'generic_free_coordinates':list(map(str,result['certificate']['free_coordinates'])),
            'all_parameter_selected_columns':result['columns'],
            'all_parameter_selected_monomials':result['selected_monomials'],
            'all_parameter_frame_minor':result['minor'],
            'original_polynomial_annihilators_checked':True,
            'smooth_quadric_identity':'A*E+B*C-D^2=0','hessian_determinant':-2,
            'all_parameter_full_kernel_dimension_claimed':False,
            'noncyclic_support_bound_not_supplied_by_this_script':True})
        print('PASS',kind,'double infinity: universal five quartics, minor',result['minor'],
              ', A*E+B*C-D^2=0, Hessian -2.',flush=True)
    if args.json:args.json.write_text(json.dumps({'date':'2026-12-03','version':1,
         'arithmetic':'exact polynomials; no generic specialization','results':records},indent=2)+'\n')


if __name__=='__main__':main()
