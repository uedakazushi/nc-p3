#!/usr/bin/env python3
"""Generic cusp finite-root quartics and an exact quadratic dependence.

2026-12-03 / v1. Rebuild the original Sym^4 H substitution operator over
QQ[m,n,tau,u,v], with tau*(tau-1) invertible and r=g12=1. Its generic
rank is 65. A canonical polynomial basis of its five-dimensional kernel
satisfies the displayed nonzero quadratic relation. All original kernel
identities and every coefficient of the quadratic identity are checked.

Only generic independence of this particular basis is asserted. The
existence of SOME independent Jacobian-dependent five-dimensional system
at every specialization follows from the separate proper-Grassmann lemma.
No scratch frame, numerical sample, or cached coefficient identity is read.
Requires Python 3, SymPy, and python-flint.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import (
    polynomial_kernel_flint,flint_to_sympy,normalize_on_columns,
    verify_original_operator,verify_quadratic_identity)

FREE=[49,60,63,67,68]
PAIRS=[(0,0),(0,1),(0,2),(0,4),(1,3),(2,2)]


def quartic_system(verbose=False):
    data=source.model()
    operator,powers,denominator,source_monomials=source.relation_operator(
        data,4,with_kernel=False)
    assert operator.shape==(97,70)
    assert source.unit_on_chart(denominator)
    certificate={}
    raw,context=polynomial_kernel_flint(operator,data['parameters'],native=True,
        certificate=certificate,verbose=verbose,name='cusp finite quartics')
    assert certificate['rank']==65 and len(raw)==5
    frame=normalize_on_columns(raw,FREE,context)
    verify_original_operator(operator,frame,data['parameters'],context)
    m,n,T,u,v=(dict(zip(map(str,data['parameters']),context.gens()))[name]
               for name in ('m','n','tau','u','v'))
    one=context.constant(1)
    H=n*(T-one)*(T*u+T+one)-m*T**3*v
    expected=[-2*n**2*T**8*v*(T-one)**3,
              n**2*T**4*(T-one)**2,
              -n**2*T**3*v*(T-one)**2/2,
              n**3*T**2*v*(T-one)**3/2,
              n**2*(T-one)**2*H]
    assert all(frame[i][j]==expected[i] for i,j in enumerate(FREE))
    coefficients=[one,-m*T*v,4*n*(T-one),T*v**2,
                  -2*n*v*(T-one),4*n**2*(T-one)**2]
    checked=verify_quadratic_identity(frame,powers,PAIRS,coefficients,context)
    assert coefficients[3] and coefficients[4] and coefficients[5]
    Y=s.symbols('Y0:5')
    relation=sum(flint_to_sympy(c,data['parameters'])*Y[i]*Y[j]
                 for (i,j),c in zip(PAIRS,coefficients))
    expected_hessian=32*source.tau**2*source.n**4*source.v**6*(source.tau-1)**4
    assert s.factor(s.hessian(relation,Y).det()-expected_hessian)==0
    return dict(data=data,operator=operator,frame=frame,context=context,
        certificate=certificate,free_coordinates=expected,relation=relation,
        relation_coefficient_rows_checked=checked,
        input_operator_denominator=denominator,
        generic_relation_hessian=expected_hessian)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args()
    result=quartic_system(args.verbose)
    record=dict(date='2026-12-03',version=1,status='PASS',
        scope='cusp j=d=1; r=g12=1; trace=1-1/tau; finite q=z^2-m*z+n',
        inverted_base_parameters='tau*(tau-1)',
        original_quartic_operator_shape=[97,70],generic_rank=65,
        generic_quartic_kernel_dimension=5,lexicographic_free_columns=FREE,
        free_monomials=['b*c*d*e','c^2*e^2','c*d*e^2','d^2*e^2','d*e^3'],
        all_original_kernel_identities_verified=True,
        relation=str(result['relation']),
        relation_coefficient_rows_checked=result['relation_coefficient_rows_checked'],
        generic_hessian_determinant=str(result['generic_relation_hessian']),
        all_parameter_independence_of_chosen_frame_claimed=False,
        all_parameter_conclusion='existence of some independent Jacobian-dependent five-plane',
        all_parameter_conclusion_uses='lem:quartic-jacobian-dependent-five-plane-specialization',
        full_specialized_quartic_space_jet_rank_bound_claimed=False)
    if args.json:args.json.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print('PASS original cusp finite quartic rank 65; five generic independent quartics;',
          result['relation_coefficient_rows_checked'],'quadratic-identity coefficient rows;',
          'nonzero generic Hessian. Uniform existence uses proper incidence.',flush=True)


if __name__=='__main__':main()
