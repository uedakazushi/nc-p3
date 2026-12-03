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
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import (
    fraction_class,polynomial_kernel_flint,sympy_to_flint,flint_to_sympy)

FREE=[49,60,63,67,68]
PAIRS=[(0,0),(0,1),(0,2),(0,4),(1,3),(2,2)]


def normalize_on_columns(frame,columns,context):
    """Exact row reduction, then canonical primitive polynomial rows."""
    Fraction=fraction_class(context)
    zero=context.constant(0)
    one=context.constant(1)
    rows=[[Fraction(x) for x in row] for row in frame]
    for k,j in enumerate(columns):
        pivot=next(i for i in range(k,len(rows)) if rows[i][j])
        rows[k],rows[pivot]=rows[pivot],rows[k]
        value=rows[k][j]
        rows[k]=[x/value for x in rows[k]]
        for i in range(len(rows)):
            if i==k or not rows[i][j]:continue
            scale=rows[i][j]
            rows[i]=[x-scale*y for x,y in zip(rows[i],rows[k])]
    answer=[]
    for k,row in enumerate(rows):
        denominator=one
        for value in row:
            denominator*=value.denominator/denominator.gcd(value.denominator)
        polynomial=[value.numerator*(denominator/value.denominator) for value in row]
        content=zero
        for value in polynomial:content=content.gcd(value)
        assert content
        polynomial=[value/content for value in polynomial]
        leading=next(value.leading_coefficient() for value in polynomial if value)
        polynomial=[value/leading for value in polynomial]
        assert polynomial[columns[k]]
        assert all(not polynomial[j] for j in columns if j!=columns[k])
        answer.append(polynomial)
    return answer


def verify_original_operator(operator,frame,parameters,context):
    zero=context.constant(0)
    for row in operator.tolist():
        original={j:sympy_to_flint(x,parameters,context) for j,x in enumerate(row) if x}
        for vector in frame:
            total=zero
            for j,value in original.items():total+=value*vector[j]
            assert not total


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
    zero=context.constant(0)
    H=n*(T-one)*(T*u+T+one)-m*T**3*v
    expected=[-2*n**2*T**8*v*(T-one)**3,
              n**2*T**4*(T-one)**2,
              -n**2*T**3*v*(T-one)**2/2,
              n**3*T**2*v*(T-one)**3/2,
              n**2*(T-one)**2*H]
    assert all(frame[i][j]==expected[i] for i,j in enumerate(FREE))
    exponents=[tuple(indices.count(i) for i in range(5)) for indices in powers]
    polynomials=[{mon:value for mon,value in zip(exponents,row) if value}
                 for row in frame]
    coefficients=[one,-m*T*v,4*n*(T-one),T*v**2,
                  -2*n*v*(T-one),4*n**2*(T-one)**2]
    total={}
    all_monomials=set()
    for (i,j),coefficient in zip(PAIRS,coefficients):
        product={}
        for left,a in polynomials[i].items():
            for right,b in polynomials[j].items():
                mon=tuple(x+y for x,y in zip(left,right))
                product[mon]=product.get(mon,zero)+a*b
        for mon,value in product.items():
            if value:
                all_monomials.add(mon)
                total[mon]=total.get(mon,zero)+coefficient*value
    assert all(not value for value in total.values())
    assert coefficients[3] and coefficients[4] and coefficients[5]
    Y=s.symbols('Y0:5')
    relation=sum(flint_to_sympy(c,data['parameters'])*Y[i]*Y[j]
                 for (i,j),c in zip(PAIRS,coefficients))
    expected_hessian=32*source.tau**2*source.n**4*source.v**6*(source.tau-1)**4
    assert s.factor(s.hessian(relation,Y).det()-expected_hessian)==0
    return dict(data=data,operator=operator,frame=frame,context=context,
        certificate=certificate,free_coordinates=expected,relation=relation,
        relation_coefficient_rows_checked=len(all_monomials),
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
