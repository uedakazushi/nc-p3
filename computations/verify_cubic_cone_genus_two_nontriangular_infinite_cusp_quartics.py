#!/usr/bin/env python3
"""Five universal quartic annihilators with a smooth quadric relation.

Cusp, r=1, g12=1, tau*(tau-1)!=0; ALL h,u,v retained including zero.
The generic kernel is used only to construct polynomial identities.  A
new polynomial frame has maximal coefficient minor 2*tau^46 and satisfies
P2^2-4*P0*P3-4*P1*P4=0 identically.  These two certificates restore every
specialization in scope, including u=0 and all zeros of generic pivots.
No caches, numerical sample, or full-kernel specialization is used.
2026-12-03 / v1.  Python 3 + SymPy.  Put computations on PYTHONPATH.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as m
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel


def input_operator(data,degree):
    source=data['source_variables'];params=data['parameters']
    ground=s.QQ.poly_ring(*params)
    input_polys=[s.Poly(f,*source) for f in data['inputs']]
    den=s.lcm([s.denom(c) for f in input_polys for c in f.coeffs()])
    assert m.unit_on_chart(den,'cusp')
    inputs=[s.Poly(s.expand(f*den),*source,domain=ground) for f in data['inputs']]
    indices=list(combinations_with_replacement(range(5),degree));polys=[];mons=set()
    for power in indices:
        f=s.Poly(1,*source,domain=ground)
        for i in power:f=f*inputs[i]
        polys.append(f.as_dict());mons.update(f.monoms())
    mons=sorted(mons)
    matrix=s.Matrix([[f.get(mon,0) for f in polys] for mon in mons])
    return matrix,indices,den,ground


def universal_quartics():
    data=m.model('cusp');D,powers,den,ground=input_operator(data,4)
    cert={};B=polynomial_kernel(D,data['parameters'],certificate=cert)
    assert D.shape==(97,70) and cert['rank']==65 and B.shape==(5,70)
    assert cert['free_columns']==[39,41,45,46,58]
    expected=[m.tau**12*m.u,2*m.tau**8*m.u,m.tau**10,2*m.tau**11*m.u,m.tau**9]
    assert all(s.expand(x-y)==0 for x,y in zip(cert['free_coordinates'],expected))
    V=m.VARIABLES;monomials=[s.prod(V[i] for i in ind) for ind in powers]
    F=[s.Poly(sum(B[j,k]*mon for k,mon in enumerate(monomials)),*V,domain=ground) for j in range(5)]
    tau,h,u=m.tau,m.h,m.u
    # exquo_ground certifies exact divisibility in Q[h,tau,u,v], even at u=0.
    H=[F[1],(F[0]-F[1].mul_ground(tau*(h*tau-h+tau**2*u))).exquo_ground(u),
       (F[3]-F[1].mul_ground(tau**2)).exquo_ground(u),
       F[2]+F[4].mul_ground(tau),F[4]]
    K=tau*(u+1)+1
    P=[H[0].mul_ground(tau**3)+H[4].mul_ground(2*tau*K),
       H[1].mul_ground(tau)-H[4].mul_ground(2*tau**2*K),
       H[2]+H[3].mul_ground(2)-H[4].mul_ground(2*tau),H[3],H[4]]
    frame=s.Matrix([[f.coeff_monomial(mon) for mon in monomials] for f in P])
    # Check ORIGINAL coefficient substitution for the restored polynomial frame.
    assert (D.to_DM().convert_to(ground)*frame.T.to_DM().convert_to(ground)).is_zero_matrix
    columns=[6,18,19,21,44]
    minor=frame[:,columns].to_DM().convert_to(ground).det().as_expr()
    assert s.expand(minor-2*tau**46)==0
    identity=P[2]**2-(P[0]*P[3]+P[1]*P[4]).mul_ground(4)
    assert identity.is_zero
    Y=s.symbols('Y0:5');quadric=Y[2]**2-4*Y[0]*Y[3]-4*Y[1]*Y[4]
    assert s.hessian(quadric,Y).det()==512
    return {'data':data,'quartics':P,'coefficient_frame':frame,'operator':D,
            'generic_certificate':cert,'selected_columns':columns,
            'selected_monomials':[str(monomials[i]) for i in columns],
            'input_denominator':str(s.factor(den)),
            'uniform_minor':str(s.factor(minor))}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=universal_quartics()
    record={'date':'2026-12-03','version':1,'status':'PASS',
            'scope':'cusp; one finite h and one infinity; r=1,g12=1,w=1-1/tau-u',
            'only_inverted_base_parameters':'tau*(tau-1)',
            'h_u_v_zero_included':True,
            'input_denominator':result['input_denominator'],
            'generic_original_quartic_operator_shape':[97,70],
            'generic_original_quartic_operator_rank':65,
            'generic_quartic_kernel_dimension':5,
            'generic_free_columns':result['generic_certificate']['free_columns'],
            'uniform_original_quartic_frame_columns':result['selected_columns'],
            'uniform_original_quartic_frame_monomials':result['selected_monomials'],
            'uniform_original_quartic_frame_minor':result['uniform_minor'],
            'uniform_quartic_relation':'P2^2-4*P0*P3-4*P1*P4=0',
            'relation_hessian_determinant':512,
            'all_parameter_frame_independence':True,
            'all_parameter_full_kernel_dimension_claimed':False,
            'noncyclic_support_bound_not_supplied_by_this_script':True}
    if args.json:args.json.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print('PASS: original universal cusp quartics; coefficient minor 2*tau^46; smooth relation with Hessian 512; all h,u,v including zero.',flush=True)


if __name__=='__main__':main()
