#!/usr/bin/env python3
"""Exact quadratic dependence of the generic nodal finite-root quartics.

2026-12-03 / v1. Rebuild the original 97-by-70 Sym^4 H operator over
QQ[m,n,r,tau,u,w]. Assume r*tau*(r-tau) invertible, g12=1, and
v=u*w-r/tau. Its generic kernel has dimension five. Canonical polynomial
rows satisfy an explicit nonzero quadratic identity; all original kernel
identities and all coefficients of this identity are verified.

Uniform existence of SOME independent Jacobian-dependent five-plane is a
separate proper-Grassmann consequence. The chosen generic frame need not
stay independent, and the full specialized I4 need not have jet rank four.
No scratch frame, cached coefficient rows, or numerical sample is read.
Requires Python 3, SymPy, and python-flint.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import (
    polynomial_kernel_flint,normalize_on_columns,verify_original_operator,
    verify_quadratic_identity,flint_to_sympy)

FREE=[54,64,67,68,69]
PAIRS=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,3),(2,4),(3,3)]


def quartic_system(verbose=False):
    data=source.model()
    operator,powers,denominator,source_monomials=source.relation_operator(
        data,4,with_kernel=False)
    assert operator.shape==(97,70)
    assert source.unit_on_chart(denominator)
    certificate={}
    raw,context=polynomial_kernel_flint(operator,data['parameters'],native=True,
        certificate=certificate,verbose=verbose,name='node finite quartics')
    assert certificate['rank']==65 and len(raw)==5
    frame=normalize_on_columns(raw,FREE,context)
    verify_original_operator(operator,frame,data['parameters'],context)
    generators=dict(zip(map(str,data['parameters']),context.gens()))
    m,n,r,T,u,w=(generators[name] for name in ('m','n','r','tau','u','w'))
    one=context.constant(1)
    delta=r-T
    rho=r-T*u*w
    expected=[n**2*r**4*T**2*delta**3*rho**2,
              -n**5*r**8*T*delta**5*rho,
              n**4*r**4*delta**4*rho**2,
              n**5*r**8*T*delta**5*rho**2,
              -n**4*r**6*delta**4*rho**2]
    assert all(frame[i][j]==expected[i] for i,j in enumerate(FREE))
    xi=m*r*rho
    eta=n*delta
    E=r**6*T**2*eta**2
    D=r**4*eta*(T**3*xi+eta*(r*T**2*u+2))
    K=xi+eta*(4*r**2*T+w)
    A=r**6*eta**2*(T**2*xi**2+2*T**2*xi*eta*(r**2*T+w)
                  -eta**2*(r**4*T**4-r**3*T**2*u-r**2-T**2*w**2))
    coefficients=[A,-E-T*w*D,-E*K,D,T**2*w**2,-2*T*w,E,one]
    checked=verify_quadratic_identity(frame,powers,PAIRS,coefficients,context)
    assert E and coefficients[-1]==one
    # The coefficient change Y3 -> Y3-T*W*Y1 has determinant one.
    Y=s.symbols('Y0:5')
    aa,dd,ee,kk,tt,ww=s.symbols('A D E K T W')
    Z=Y[3]-tt*ww*Y[1]
    quadric=Z**2+dd*Y[0]*Z+aa*Y[0]**2-ee*Y[0]*Y[1]-ee*kk*Y[0]*Y[2]+ee*Y[2]*Y[4]
    assert s.factor(s.hessian(quadric,Y).det()-2*ee**4)==0
    return dict(data=data,operator=operator,frame=frame,context=context,
        certificate=certificate,free_coordinates=expected,
        relation_coefficients=dict(A=A,D=D,E=E,K=K),
        relation_coefficient_rows_checked=checked,
        input_operator_denominator=denominator,
        generic_relation_hessian=2*E**4)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args()
    result=quartic_system(args.verbose)
    record=dict(date='2026-12-03',version=1,status='PASS',
        scope='node T=1,(1,1); g12=1; v=u*w-r/tau; finite q=z^2-m*z+n',
        inverted_base_parameters='r*tau*(r-tau)',
        original_quartic_operator_shape=[97,70],generic_rank=65,
        generic_quartic_kernel_dimension=5,lexicographic_free_columns=FREE,
        free_monomials=['b*e^3','c*e^3','d^2*e^2','d*e^3','e^4'],
        all_original_kernel_identities_verified=True,
        relation='Z^2+D*F0*Z+A*F0^2-E*F0*F1-E*K*F0*F2+E*F2*F4=0; Z=F3-tau*w*F1',
        relation_coefficient_rows_checked=result['relation_coefficient_rows_checked'],
        generic_hessian_determinant='2*n^8*r^24*tau^8*(r-tau)^8',
        all_parameter_independence_of_chosen_frame_claimed=False,
        all_parameter_conclusion='existence of some independent Jacobian-dependent five-plane',
        all_parameter_conclusion_uses='lem:quartic-jacobian-dependent-five-plane-specialization',
        full_specialized_quartic_space_jet_rank_bound_claimed=False)
    if args.json:args.json.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print('PASS original node finite quartic rank 65; five generic independent quartics;',
          result['relation_coefficient_rows_checked'],'quadratic-identity coefficient rows;',
          'Hessian 2*E^4. Uniform existence uses proper incidence.',flush=True)


if __name__=='__main__':main()
