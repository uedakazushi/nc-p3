#!/usr/bin/env python3
"""Exact two-centre covering of the moving-jet node lines 2*lambda^2=1.

2026-12-03 / v1. The scalar and Jordan families are excluded for every
a != 0. Regenerate polynomial linear and ordinary relations over QQ(lambda,a),
and exact nonzero maximal minors of their constant-symmetrizer operators.
Specialize the two products (centre determinant)*(symmetrizer minor) to
QQ(sqrt(2))[a]. Their monic gcd is a power of a, which proves that the two
certified open subsets cover every allowed jet parameter, including all
nonrational values. No irreducibility test or numerical upper rank bound
is used. Conjugation covers the second root of 2*lambda^2=1.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import sympy as s
from cubic_cone_genus_two_moving_jet import input_chart, LAM, JET
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
import verify_cubic_cone_genus_two_moving_jet_duality as duality


def specialize_polynomial(expression,field,parameter):
    """Apply QQ[lambda,a] -> field[a] using only exact native arithmetic."""
    target=field.poly_ring(JET)
    a=target.from_sympy(JET)
    lam=field.from_sympy(parameter)
    answer=target.zero
    for (i,j),coefficient in s.Poly(expression,LAM,JET,domain=s.QQ).terms():
        answer+=target(field.convert(coefficient)*lam**i)*a**j
    return answer


def generic_centre(sections,kappa,linear_relations,index):
    centre_matrix=s.Matrix(4,4,
        lambda i,j:linear_relations[j,5*i+index])
    determinant=s.factor(centre_matrix.det(method='domain-ge'))
    assert determinant!=0
    inputs=[section for i,section in enumerate(sections) if i!=index]
    ordinary=duality.ordinary_operator(inputs,kappa)
    relations=polynomial_kernel(ordinary,(LAM,JET))
    assert relations.shape==(4,40)
    sigma=duality.symmetrizer(relations)
    certificate={}
    kernel=polynomial_kernel(sigma,(LAM,JET),certificate=certificate)
    assert kernel.shape==(0,16) and certificate['rank']==16
    # polynomial_kernel verifies the full ordinary coefficient identity.
    # The symmetrizer certificate specifies an original 16-by-16 minor.
    return determinant,certificate


def check_family(off_diagonal):
    start=time.monotonic()
    _,_,sections,kappa,_=input_chart('node',off_diagonal)
    linear=duality.linear_operator(sections,kappa)
    first=polynomial_kernel(linear,(LAM,JET))
    assert first.shape==(4,20)
    field=s.QQ.algebraic_field(s.sqrt(2))
    ring=field.poly_ring(JET)
    parameter=s.sqrt(2)/2
    gcd=ring.zero
    certificates=[]
    expected_degrees=(55,51) if off_diagonal else (20,17)
    for index,expected_degree in zip((1,2),expected_degrees):
        determinant,certificate=generic_centre(sections,kappa,first,index)
        centre=specialize_polynomial(determinant,field,parameter)
        minor=specialize_polynomial(certificate['determinant'],field,parameter)
        assert centre and minor
        product=centre*minor
        assert product.degree()==expected_degree
        gcd=ring.gcd(gcd,product)
        gcd=ring.quo(gcd,ring(gcd.LC))
        certificates.append(dict(centre=index,
            centre_determinant=str(ring.to_sympy(centre)),
            specialized_product_degree=int(product.degree()),
            symmetrizer_minor_rows=certificate['rows'],
            symmetrizer_minor_columns=certificate['columns'],
            ordinary_coefficient_identity='PASS over QQ[lambda,a]'))
        print('PASS node',('Jordan' if off_diagonal else 'scalar'),
              'centre e'+str(index),'specialized degree',expected_degree,
              flush=True)
    exponent=14 if off_diagonal else 15
    assert gcd==ring.from_sympy(JET**exponent)
    return dict(kind='node',off_diagonal=off_diagonal,
        parameter_equation='2*lambda**2-1',coefficient_field='QQ(sqrt(2))',
        chosen_parameter='sqrt(2)/2',conjugate_parameter='-sqrt(2)/2',
        centre_certificates=certificates,monic_product_gcd='a**'+str(exponent),
        all_nonzero_jet_parameters_excluded=True,
        seconds=round(time.monotonic()-start,3))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--family',choices=['scalar','jordan','all'],default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    values=[0,1] if args.family=='all' else [int(args.family=='jordan')]
    results=[check_family(value) for value in values]
    if args.json:
        args.json.write_text(json.dumps(dict(
            schema='nc-p3-moving-jet-quadratic-lines-v1',date='2026-12-03',
            results=results),indent=2)+'\n')
    print('PASS: both conjugate lambda values; every a != 0',flush=True)


if __name__=='__main__':
    main()
