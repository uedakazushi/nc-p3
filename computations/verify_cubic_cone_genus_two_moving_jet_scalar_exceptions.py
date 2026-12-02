#!/usr/bin/env python3
"""Exclude three scalar lambda-lines for every moving jet parameter a != 0.

2026-12-03 / v1. Requires Python 3, SymPy and python-flint. Every coefficient
identity and every specified minor is regenerated from the common H5 chart.
Exact univariate minor interpolation uses its proved degree bound. Rational
exceptional fibres are rebuilt before computing their exact kernels; a
specialization of a possibly degenerate generic kernel frame is not used.

Only the necessary symmetrizer obstruction is invoked. No determinant
irreducibility, Jacobian test or sufficient AS assertion is required.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import sympy as s
import cubic_cone_genus_two_coefficients as c
from cubic_cone_genus_two_moving_jet import input_chart, JET
import verify_cubic_cone_genus_two_joint_polar_special as special
import verify_cubic_cone_genus_two_joint_polar_scalar as scalar
import verify_cubic_cone_genus_two_joint_jordan as jordan

PAIRS=list(combinations_with_replacement(range(4),2))
CASES=[
    ('node',s.Rational(-1,2),150,JET**6*(120*JET+7)**2,
     s.Rational(-7,120),2,-6000),
    ('cusp',s.Rational(-5,2),2560,JET**4*(128*JET+3)**4,
     s.Rational(-3,128),11,40960),
    ('cusp',s.Rational(1,4),-112608,JET**10*(696*JET-49)**5,
     s.Rational(49,696),4,26125056),
]


def sections_at(kind,parameter,jet_parameter=JET):
    """Use a polynomial frame obtained by scaling the first three by a."""
    _,_,sections,kappa,_=input_chart(kind,0,parameter=parameter,
                                    jet_parameter=jet_parameter)
    a=s.sympify(jet_parameter)
    sections=[{key:s.expand(value*(a if i<3 else 1))
               for key,value in section.items()}
              for i,section in enumerate(sections)]
    return sections,kappa


def linear_operator(sections,kappa):
    out=s.zeros(24,20)
    for j in range(4):
        for i in range(5):
            for key,value in c.multiply(sections[i],kappa[j]).items():
                out[special.LI[key],5*j+i]=value
    return out


def centre_determinant(relations,index=1):
    return s.factor(s.Matrix(4,4,
        lambda i,j:relations[j,5*i+index]).det())


def ordinary_operator(sections,kappa,centre=1):
    indices=[i for i in range(5) if i!=centre]
    out=s.zeros(54,40)
    for i in range(4):
        for n,(j,k) in enumerate(PAIRS):
            product=c.multiply(sections[indices[j]],sections[indices[k]])
            for key,value in c.multiply(product,kappa[i]).items():
                out[c.OUT_INDEX[key],10*i+n]=s.expand(value)
    return out


def symmetrizer(relations):
    assert relations.shape==(4,40)
    return s.Matrix([
        [(relations[j,10*b+n] if i==u else 0)
         -(relations[i,10*b+n] if j==u else 0)
         for u in range(4) for b in range(4)]
        for i,j in combinations(range(4),2) for n in range(10)])


def check_case(kind,parameter,expected_det,expected_gcd,point,trials,
               expected_point_det):
    sections,kappa=sections_at(kind,parameter)
    linear=linear_operator(sections,kappa)
    first=scalar.exact_polynomial_kernel(linear)
    assert first.shape==(4,20)
    determinant=centre_determinant(first)
    assert determinant==expected_det
    ordinary=ordinary_operator(sections,kappa)
    relations=scalar.exact_polynomial_kernel(ordinary)
    assert relations.shape==(4,40)
    # exact_polynomial_kernel checks these full coefficient identities.
    sigma=symmetrizer(relations)
    gcd,certificate=jordan.rank_gcd(sigma.subs(JET,jordan.l),16,trials)
    gcd=s.factor(gcd.subs(jordan.l,JET))
    assert s.Poly(gcd,JET).monic()==s.Poly(expected_gcd,JET).monic()
    assert s.Poly(expected_gcd,JET).sqf_part().monic()==s.Poly(
        JET*(JET-point),JET).monic()

    # At the one permitted root of the selected-minor gcd, recompute all
    # relations over QQ.  These matrices are independent of the generic
    # kernel frame and certify the remaining fibre directly.
    fixed,kappa=sections_at(kind,parameter,point)
    fixed_linear=linear_operator(fixed,kappa)
    first_rows,linear_certificate=c.exact_kernel(fixed_linear)
    first=s.Matrix(first_rows)
    assert first.shape==(4,20)
    fixed_det=centre_determinant(first)
    assert fixed_det==expected_point_det
    fixed_ordinary=ordinary_operator(fixed,kappa)
    rows,ordinary_certificate=c.exact_kernel(fixed_ordinary)
    relations=s.Matrix(rows)
    assert relations.shape==(4,40)
    kernel,symmetrizer_certificate=c.exact_kernel(symmetrizer(relations))
    assert not kernel and symmetrizer_certificate['rank']==16
    assert linear_certificate['rank']==16
    assert ordinary_certificate['rank']==36
    return dict(kind=kind,parameter=str(parameter),centre=1,
        centre_determinant=str(determinant),
        selected_minor_gcd_up_to_constant=str(expected_gcd),
        selected_minor_certificate=certificate,
        exceptional_jet_parameter=str(point),
        exceptional_centre_determinant=str(fixed_det),
        exceptional_rank_certificates=dict(linear=linear_certificate,
            ordinary=ordinary_certificate,symmetrizer=symmetrizer_certificate),
        coefficient_identities_verified=True,
        all_nonzero_jet_parameters_excluded=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    results=[]
    for case in CASES:
        answer=check_case(*case)
        results.append(answer)
        print('PASS',answer['kind'],'lambda='+answer['parameter'],
              'all a != 0; exceptional a='+answer['exceptional_jet_parameter'],
              flush=True)
    if args.output:
        args.output.write_text(json.dumps(dict(
            schema='nc-p3-moving-jet-scalar-exceptions-v1',
            date='2026-12-03',results=results),indent=2)+'\n')


if __name__=='__main__':
    main()
