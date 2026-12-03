#!/usr/bin/env python3
"""Original quartics and quadratic dependence for both nodal (1,3) patterns.

2026-12-03 / v2. Rebuilds the original Sym^4 H5 operator after the proved
finite-duality reduction and fibre scaling. The generic kernel has five
independent polynomial rows; every row is checked against the ORIGINAL
operator. A stated nonzero quadratic relation is checked in every target
degree-eight coefficient. No cached frame or numerical sample is read.

Uniform existence of SOME independent Jacobian-dependent five-plane on
the full determinant parameter space follows separately from proper
Grassmann incidence. No particular frame is specialized to a boundary,
and the full special quartic kernel is not asserted to have jet rank four.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_one_three as source
from cubic_cone_genus_two_flint_kernel import (
    polynomial_kernel_flint, sympy_to_flint, flint_to_sympy,
    verify_quadratic_identity)


PAIRS=list(combinations_with_replacement(range(5),2))


def relation_coefficients(pattern):
    """Coefficients in PAIRS order for the deterministic original kernel."""
    r,h,p,q=source.r,source.g11,source.g12,source.g22
    A,l=source.alpha,source.lam
    if pattern=='chain':
        return [0,0,0,0,1,-h*p*r,0,2*h*h*p*r,2*h*h*p**3*r,0,
                -h*p*r,-h*p**3*r-h*p*r**3-2*h*q*q+2*q*r,0,
                -p*r**3*(-h*q*q+2*h*r+2*q*r),
                p**3*q*r**3*(-h*q+2*r)]
    if pattern=='separate':
        return [0,0,A**3*r,0,0,-r*r/2,
                -A*A*(-2*A*A*l*r*r+A*A*r**3-2*h*q*q-2*q*r),
                2*A*(A+l*r**3),-2*r*r,-2*A**4*(h*q+r)**2,
                -2*A*A*(A*A*h+A*r+h*q*q+q*r),-2*A**3*r,
                -2*A*A*(l*l*r**4+1),4*A*l*r**3,-2*r*r]
    raise ValueError(pattern)


def hessian_determinant(coefficients,context):
    zero=context.constant(0)
    H=[[zero for _ in range(5)] for _ in range(5)]
    for (i,j),c in zip(PAIRS,coefficients):
        H[i][j]+=c
        H[j][i]+=c
    determinant=zero
    for perm in permutations(range(5)):
        inversions=sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        term=context.constant((-1)**inversions)
        for i,j in enumerate(perm):term*=H[i][j]
        determinant+=term
    return determinant


def quartic_system(pattern,verbose=False,check_relation_rank=False):
    joint='nontriangular' if pattern=='separate' else 'general'
    data=source.normalized_model(pattern,joint,'g12')
    operator,powers,denominator,_=source.relation_operator(data,4,False)
    assert operator.shape==((97,70) if pattern=='separate' else (87,70))
    assert source.unit_on_chart(denominator,data['unit_factors'])
    certificate={}
    frame,context=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_'+pattern+'_quartics')
    assert certificate['rank']==65 and len(frame)==5
    r,A,h,p=source.r,source.alpha,source.g11,source.g12
    expected_columns=([13,32,43,48,51] if pattern=='separate' else [41,48,49,50,53])
    expected_values=([-2*A**3*r**6,-2*A**3*r**5,-A*A*r**5,A*A*r**4,A**3*r**5]
        if pattern=='separate' else [h**3*p**4*r**3,p*p*r*r,-h*p**3*r**3,h*p**3*r,h*p*r])
    assert certificate['free_columns']==expected_columns
    assert all(s.cancel(a-b)==0 for a,b in zip(certificate['free_coordinates'],expected_values))
    coefficients=[sympy_to_flint(s.sympify(c),data['parameters'],context)
                  for c in relation_coefficients(pattern)]
    assert any(coefficients)
    rows=verify_quadratic_identity(frame,powers,PAIRS,coefficients,context)
    hessian=hessian_determinant(coefficients,context)
    expected_hessian=(-16*A**10*r**4 if pattern=='separate' else -2*h**3*p**3*r**3)
    assert hessian==sympy_to_flint(expected_hessian,data['parameters'],context)

    # Optional independent reconstruction of ALL quadratic dependencies.
    # Native polynomial input avoids expanding a large intermediate matrix
    # through SymPy while retaining the original-row verification.
    relation_rank=None
    if check_relation_rank:
        zero=context.constant(0)
        exponents=[tuple(term.count(i) for i in range(5)) for term in powers]
        polynomials=[{mon:c for mon,c in zip(exponents,row) if c} for row in frame]
        products=[]
        for i,j in PAIRS:
            product={}
            for u,a in polynomials[i].items():
                for v,b in polynomials[j].items():
                    mon=tuple(x+y for x,y in zip(u,v))
                    product[mon]=product.get(mon,zero)+a*b
            products.append({mon:c for mon,c in product.items() if c})
        monomials=sorted(set().union(*(p.keys() for p in products)))
        matrix=[[p.get(mon,zero) for p in products] for mon in monomials]
        relation_certificate={}
        relation_frame,_=polynomial_kernel_flint(matrix,data['parameters'],
            certificate=relation_certificate,native=True,
            coefficient_context=context,verbose=verbose,
            name='node_one_three_'+pattern+'_quadratic_dependence')
        relation_rank=relation_certificate['rank']
        assert relation_rank==14 and len(relation_frame)==1

    return dict(pattern=pattern,original_shape=list(operator.shape),
        parameter_symbols=list(map(str,data['parameters'])),
        original_operator_denominator=str(denominator),
        original_generic_rank=65,generic_quartic_kernel_dimension=5,
        free_columns=certificate['free_columns'],
        free_coordinates=[str(s.factor(x)) for x in certificate['free_coordinates']],
        all_original_kernel_rows_verified=True,
        nonzero_quadratic_relation_coefficients=list(map(str,relation_coefficients(pattern))),
        target_degree_eight_coefficient_rows_verified=rows,
        generic_relation_hessian=str(s.factor(flint_to_sympy(hessian,data['parameters']))),
        all_quadratic_products_rank=relation_rank,
        uniform_conclusion='some independent Jacobian-dependent five-plane in every fibre',
        uniform_conclusion_uses='integral determinant base, fibre scaling and proper Grassmann incidence',
        special_frame_independence_claimed=False,
        full_special_quartic_kernel_jet_rank_claimed=False,
        actual_window_existence_or_exclusion_claimed=False)


def triangular_bound(pattern,verbose=False):
    data=source.normalized_model(pattern,'triangular')
    operator,_,denominator,_=source.relation_operator(data,4,False)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_'+pattern+'_triangular_quartics')
    rank=63 if pattern=='separate' else 62
    assert certificate['rank']==rank and len(frame)==70-rank
    assert source.unit_on_chart(denominator,data['unit_factors'])
    return dict(original_shape=list(operator.shape),generic_rank=rank,
        uniform_quartic_lower_bound=70-rank,
        parameters=list(map(str,data['parameters'])),denominator=str(denominator),
        all_original_kernel_rows_verified=True,
        uniform_bound_uses='rank specialization over an integral localized parameter ring',
        special_frame_independence_claimed=False)


def chain_zero_diagonal_bound(verbose=False):
    data=source.normalized_model('chain','general','g12')
    data['inputs']=[s.cancel(f.subs(source.g11,0)) for f in data['inputs']]
    data['parameters']=tuple(x for x in data['parameters'] if x!=source.g11)
    operator,_,denominator,_=source.relation_operator(data,4,False)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_chain_zero_diagonal_quartics')
    assert operator.shape==(87,70) and certificate['rank']==62 and len(frame)==8
    assert source.unit_on_chart(denominator,data['unit_factors'])
    return dict(original_shape=[87,70],generic_rank=62,uniform_quartic_lower_bound=8,
        parameters=list(map(str,data['parameters'])),denominator=str(denominator),
        all_original_kernel_rows_verified=True,
        scope='chain beta=1, g11=0, g12 and r invertible, g22 arbitrary',
        uniform_bound_uses='rank specialization over an integral localized parameter ring',
        special_frame_independence_claimed=False)


def separate_line_bound(verbose=False):
    data=source.normalized_model('separate','nontriangular')
    u=source.g11
    data['inputs']=[s.cancel(f.subs(source.g22,-source.alpha-source.r/u))
                    for f in data['inputs']]
    data['parameters']=tuple(x for x in data['parameters'] if x!=source.g22)
    data['unit_factors']=(source.r,u)
    operator,_,denominator,_=source.relation_operator(data,4,False)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_separate_line_quartics')
    assert operator.shape==(97,70) and certificate['rank']==63 and len(frame)==7
    assert source.unit_on_chart(denominator,data['unit_factors'])
    return dict(original_shape=[97,70],generic_rank=63,uniform_quartic_lower_bound=7,
        parameters=list(map(str,data['parameters'])),denominator=str(denominator),
        all_original_kernel_rows_verified=True,
        scope='separate g12=1; g11*(alpha+g22)+r=0; r,g11 invertible; alpha,lambda arbitrary',
        uniform_bound_uses='rank specialization over an integral localized parameter ring',
        special_frame_independence_claimed=False)


def separate_conic_bound(verbose=False):
    data=source.normalized_model('separate','nontriangular')
    r,A=source.r,source.alpha
    substitution={source.lam:0,source.g11:(2*A-r**4)/r,source.g22:A+r**-2}
    data['inputs']=[s.cancel(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    data['parameters']=(A,r)
    data['unit_factors']=(r,)
    operator,_,denominator,_=source.relation_operator(data,4,False)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_separate_conic_quartics')
    assert operator.shape==(87,70) and certificate['rank']==61 and len(frame)==9
    assert source.unit_on_chart(denominator,data['unit_factors'])
    return dict(original_shape=[87,70],generic_rank=61,uniform_quartic_lower_bound=9,
        parameters=list(map(str,data['parameters'])),denominator=str(denominator),
        all_original_kernel_rows_verified=True,
        scope='separate g12=1, lambda=0, g11=(2*alpha-r^4)/r, g22=alpha+r^-2; r invertible',
        uniform_bound_uses='rank specialization over an integral localized parameter ring',
        includes_alpha_zero=True,special_frame_independence_claimed=False)


def separate_triangular_line_bound(verbose=False):
    data=source.normalized_model('separate','triangular')
    data['inputs']=[s.cancel(f.subs(source.g21,-source.alpha*source.g11))
                    for f in data['inputs']]
    data['parameters']=tuple(x for x in data['parameters'] if x!=source.g21)
    operator,_,denominator,_=source.relation_operator(data,4,False)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='node_one_three_separate_triangular_line_quartics')
    assert operator.shape==(97,70) and certificate['rank']==61 and len(frame)==9
    assert source.unit_on_chart(denominator,data['unit_factors'])
    return dict(original_shape=[97,70],generic_rank=61,uniform_quartic_lower_bound=9,
        parameters=list(map(str,data['parameters'])),denominator=str(denominator),
        all_original_kernel_rows_verified=True,
        scope='separate g12=0, g22=-r/g11, g21=-alpha*g11; r,g11 invertible',
        uniform_bound_uses='rank specialization over an integral localized parameter ring',
        includes_alpha_and_lambda_zero=True,special_frame_independence_claimed=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true')
    parser.add_argument('--check-relation-rank',action='store_true')
    args=parser.parse_args()
    result={}
    for pattern in ('separate','chain'):
        result[pattern]=quartic_system(pattern,args.verbose,args.check_relation_rank)
        print(pattern,'original rank65; independent five quartics; nonzero quadratic identity PASS',flush=True)
        print('free columns',result[pattern]['free_columns'],
              'free coordinates',result[pattern]['free_coordinates'],flush=True)
        print('Hessian',result[pattern]['generic_relation_hessian'],flush=True)
        result[pattern+'_triangular']=triangular_bound(pattern,args.verbose)
        print(pattern,'triangular uniform quartic lower bound',
              result[pattern+'_triangular']['uniform_quartic_lower_bound'],'PASS',flush=True)
    result['chain_zero_diagonal']=chain_zero_diagonal_bound(args.verbose)
    print('chain g11=0, g12 nonzero: uniform quartic lower bound8 PASS',flush=True)
    result['separate_line']=separate_line_bound(args.verbose)
    print('separate g11*(alpha+g22)+r=0: uniform quartic lower bound7 PASS',flush=True)
    result['separate_conic']=separate_conic_bound(args.verbose)
    print('separate conic closed family: uniform quartic lower bound9 PASS',flush=True)
    result['separate_triangular_line']=separate_triangular_line_bound(args.verbose)
    print('separate triangular g21+alpha*g11=0: uniform quartic lower bound9 PASS',flush=True)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
