#!/usr/bin/env python3
"""Exact boundary certificates for the moving-jet scalar families.

2026-12-03 / v1.  The generic necessary-duality minor has four mixed
curves.  They are rationally parametrized here, and the complete ordinary
relation kernel is rebuilt on each curve.  Two explicitly fixed projection
centres give univariate open polynomials; their gcd controls every common
zero, including isolated points.  Three rational vertical lines and the
two specified horizontal lines are treated in the same way.

This checker does not infer a family statement from finitely many samples.
Every relation is verified on all coefficient rows.  A recorded nonzero
16-by-16 minor and an invertible linear centre invoke the necessary
symmetrizer obstruction.  Completeness of the scalar surface additionally
uses the generic moving-jet duality certificate, the common-factor cases,
the cusp lambda=-5/2 line, and the two quadratic-field vertical lines.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import sympy as s

from cubic_cone_genus_two_moving_jet import input_chart, LAM, JET
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_moving_jet_duality import (
    linear_operator, ordinary_operator, symmetrizer,
)

Z=s.symbols('z')
E1=(0,1,0,0,0)
E2=(0,0,1,0,0)
E01=(1,1,0,0,0)

CURVES={
    'node_linear':('node',Z,-1/(16*(7*Z+1))),
    'node_quadratic':('node',s.Rational(3,4)+25*(1-Z)/(8*Z**2),-Z**2/100),
    'cusp_linear':('cusp',Z,-1/(64*Z**2+224*Z+288)),
    'cusp_quadratic':('cusp',-(Z**2+3)/(2*(Z**2-1)),-(Z-1)**2/(64*(Z-2)**2)),
    'node_jump':('node',Z,s.Rational(1,4)),
    'cusp_jump':('cusp',Z,s.Rational(1,16)),
    'node_three_quarters':('node',s.Rational(3,4),Z),
    'node_one_eighth':('node',s.Rational(1,8),Z),
    'cusp_minus_seven_sixths':('cusp',-s.Rational(7,6),Z),
    'cusp_minus_three_halves':('cusp',-s.Rational(3,2),Z),
    'cusp_quadratic_infinity':('cusp',-s.Rational(1,2),-s.Rational(1,64)),
}

EXPECTED_GCD={
    'node_linear':Z*(Z-1),
    'node_quadratic':Z*(2*Z-5)*(3*Z-5)*(2*Z**2+25*Z-25),
    'cusp_linear':Z,
    'cusp_quadratic':(Z-2)*(Z-1)*(Z+1)*(Z**2-3)*(Z**2+3),
    'node_jump':Z*(Z-1),
    'cusp_jump':Z,
    'node_three_quarters':Z,
    'node_one_eighth':Z,
    'cusp_minus_seven_sixths':Z,
}


def squarefree(poly):
    return s.Poly(poly,Z,domain=s.QQ).sqf_part().monic()


def numerator(rational):
    return s.fraction(s.cancel(rational))[0]


def denominator(rational):
    return s.fraction(s.cancel(rational))[1]


def verify_curve_coverage():
    """Check identities used to prove coverage, not only membership."""
    l,a=LAM,JET
    qn=1024*a*a*l*l-1536*a*a*l+576*a*a+64*a*l+52*a+1
    qc=9216*a*a*l*l+21504*a*a*l+12544*a*a+64*a*l*l+128*a*l+176*a+1
    assert s.expand(qn-((8*a*(4*l-3)+1)**2+100*a))==0
    equations={
        'node_linear':112*a*l+16*a+1,
        'node_quadratic':qn,
        'cusp_linear':64*a*l*l+224*a*l+288*a+1,
        'cusp_quadratic':qc,
    }
    for name,equation in equations.items():
        _,lm,am=CURVES[name]
        assert s.cancel(equation.subs({l:lm,a:am}))==0
    _,lm,am=CURVES['node_quadratic']
    assert s.cancel((8*a*(4*l-3)+1).subs({l:lm,a:am})-Z)==0

    # On Qc=0, away from lambda=-1/2 and a=-1/128 this is the inverse.
    inv=(32*a*(10*l+1)+2*l-1)/((128*a+1)*(2*l+1))
    domain=s.QQ.frac_field(l)
    divisor=s.Poly(qc,a,domain=domain)
    tests=[inv**2-(2*l-3)/(2*l+1),
           (64*a+1)*inv**2-(256*a+2)*inv+256*a+1]
    for test in tests:
        quotient,remainder=s.Poly(numerator(test),a,domain=domain).div(divisor)
        assert remainder.is_zero
        # In particular these identities are valid even on fibres where
        # the a^2 coefficient of Qc vanishes.
        s.Poly(quotient.as_expr(),l,a,domain=s.QQ)
    # The second identity gives 64a(z-2)^2+(z-1)^2=0.
    # z=2 would give 1=0; z^2=1 contradicts the first identity.
    assert s.expand(qc.subs(l,-s.Rational(1,2))-(64*a+1)**2)==0
    assert s.expand(qc.subs(a,-s.Rational(1,128))-(2*l+5)**2/64)==0
    _,lm,am=CURVES['cusp_quadratic']
    for test in (lm+s.Rational(5,2),am+s.Rational(1,128)):
        assert s.Poly(numerator(test),Z).rem(s.Poly(Z**2-2,Z)).is_zero
    assert s.gcd(s.Poly((Z-2)*(Z**2-1),Z),s.Poly(Z**2-2,Z)).degree()==0
    return {'mixed_curve_equations':equations,
            'node_quadratic_inverse':8*a*(4*l-3)+1,
            'cusp_quadratic_inverse':inv,
            'cusp_parameter_infinity':{'lambda':-s.Rational(1,2),'a':-s.Rational(1,64)},
            'cusp_inverse_exception':{'lambda':-s.Rational(5,2),'a':-s.Rational(1,128)},
            'identities':'PASS; all finite points are covered, with the stated infinity point'}


def curve_input(name):
    kind,l,a=CURVES[name]
    _,_,sections,kappa,_=input_chart(kind,0)
    substitution={LAM:l,JET:a}
    sections=[{key:s.cancel(value.subs(substitution)) for key,value in f.items()}
              for f in sections]
    denominator=s.lcm([s.denom(value) for f in sections for value in f.values()])
    sections=[{key:s.cancel(denominator*value).expand() for key,value in f.items()}
              for f in sections]
    linear=linear_operator(sections,kappa)
    frame=polynomial_kernel(linear,(Z,))
    assert frame.shape==(4,20)
    return sections,kappa,frame,denominator


def centre_certificate(name,centre,datum):
    sections,kappa,frame,denominator=datum
    linear_centre=s.Matrix(4,4,lambda i,j:
        sum(centre[k]*frame[j,5*i+k] for k in range(5)))
    centre_det=s.factor(linear_centre.det(method='domain-ge'))
    assert centre_det!=0
    pivot=next(i for i,value in enumerate(centre) if value)
    inputs=[]
    for j in range(5):
        if j==pivot:
            continue
        keys=sections[j].keys()|sections[pivot].keys()
        inputs.append({key:s.expand(sections[j].get(key,0)
            -s.Rational(centre[j],centre[pivot])*sections[pivot].get(key,0))
            for key in keys})
    ordinary=ordinary_operator(inputs,kappa)
    relations=polynomial_kernel(ordinary,(Z,))
    assert relations.shape==(4,40)
    sigma=symmetrizer(relations)
    certificate={}
    sym_kernel=polynomial_kernel(sigma,(Z,),certificate=certificate)
    assert sym_kernel.shape==(0,16) and certificate['rank']==16
    certificate['determinant']=s.factor(certificate['determinant'])
    open_polynomial=squarefree(centre_det*certificate['determinant'])
    return {'centre':centre,'centre_determinant':centre_det,
            'ordinary_relation_shape':[4,40],
            'ordinary_full_coefficient_identity':'PASS over QQ[z]',
            'symmetrizer_certificate':certificate,
            'squarefree_open_polynomial':s.factor(open_polynomial.as_expr())}


def analyze_pair(name):
    start=time.monotonic()
    centres=(E2,E01) if name in ('node_three_quarters','cusp_minus_seven_sixths') else (E1,E2)
    datum=curve_input(name)
    certificates=[centre_certificate(name,centre,datum) for centre in centres]
    polynomials=[squarefree(c['squarefree_open_polynomial']) for c in certificates]
    gcd=s.gcd(*polynomials).monic()
    assert gcd==squarefree(EXPECTED_GCD[name])
    # This is a univariate gcd.  It controls every common zero over an
    # algebraic closure; no two-variable gcd is used for point exclusion.
    kind,l,a=CURVES[name]
    parameter_denominator=denominator(l)*denominator(a)
    assert squarefree(parameter_denominator).rem(squarefree(datum[3])).is_zero
    permitted_exceptions=numerator(a)*numerator(l)
    if kind=='node':
        permitted_exceptions*=numerator(l-1)
    permitted_exceptions*=parameter_denominator
    if name=='cusp_quadratic':
        permitted_exceptions*=Z**2-3
    assert squarefree(permitted_exceptions).rem(gcd).is_zero
    out={'name':name,'kind':kind,'lambda_map':l,'a_map':a,
         'section_denominator':datum[3],
         'centres':certificates,'squarefree_gcd':s.factor(gcd.as_expr()),
         'seconds':round(time.monotonic()-start,3)}
    print(json.dumps({k:out[k] for k in ('name','squarefree_gcd','seconds')},default=str),flush=True)
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    coverage=verify_curve_coverage()
    pairs={name:analyze_pair(name) for name in EXPECTED_GCD}
    # The only allowed unresolved parameters on the four mixed curves
    # after two-centre gcds are z^2=3 on the cusp quadratic curve.
    name='cusp_minus_three_halves'
    half=centre_certificate(name,E1,curve_input(name))
    _,lm,am=CURVES['cusp_quadratic']
    residual=s.Poly(Z**2-3,Z,domain=s.QQ)
    assert s.Poly(numerator(lm+s.Rational(3,2)),Z).rem(residual).is_zero
    half_open=half['squarefree_open_polynomial']
    restricted=numerator(half_open.subs(Z,am))
    assert s.gcd(s.Poly(restricted,Z),residual).degree()==0
    assert s.gcd(s.Poly(s.denom(am),Z),residual).degree()==0
    infinity=centre_certificate('cusp_quadratic_infinity',E1,
                                curve_input('cusp_quadratic_infinity'))
    assert squarefree(infinity['squarefree_open_polynomial']).degree()==0
    data={'scope':'Complete four mixed curves, three rational vertical lines, and two specified horizontal lines; remaining dependencies stated in module docstring',
          'curve_coverage':coverage,'pairs':pairs,
          'cusp_quadratic_remaining_two_points':{
              'parameter_polynomial':Z**2-3,'lambda':-s.Rational(3,2),
              'a_minimal_polynomial':1024*JET**2+128*JET+1,
              'vertical_certificate':half,'restricted_open_gcd':1},
          'cusp_quadratic_infinity_certificate':infinity,
          'conclusion':'All asserted curves and lines are excluded for the permitted a and lambda; common-factor node lambda=1 and cusp lambda=0 are invoked explicitly.'}
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(data,default=str,indent=2)+'\n')
    print('PASS',flush=True)


if __name__=='__main__':
    main()
