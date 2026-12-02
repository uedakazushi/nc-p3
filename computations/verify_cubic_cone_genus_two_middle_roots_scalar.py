#!/usr/bin/env python3
"""Uniform scalar exclusion on the symmetric residual-root divisor.

2026-12-03 / v1.  r=1,tau=2,roots(-1/2,1/2),Lambda=<u^2+a,u>,a!=0.
The full H5 space is constructed in the separate middle chart.  A generic
ordinary-duality minor has four (node) or five (cusp) rational component
curves.  On each curve all relation kernels are rebuilt over QQ(z), and
two fixed centres give a univariate gcd.  Every permitted remaining root
is a rational point and is explicitly covered by another recorded open.

All linear and ordinary quadratic relations are verified on every original
coefficient row.  No kernel frame is assumed to specialize as a full basis,
and no multivariate gcd is used to discard isolated common zeros.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import sympy as s

from cubic_cone_genus_two_moving_roots import input_chart,LAM,JET
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_moving_jet_duality import (
    linear_operator,ordinary_operator,symmetrizer,
)

Z=s.symbols('z')
E03=(1,0,0,1,0)
E04=(1,0,0,0,1)
E12=(0,1,1,0,0)
E13=(0,1,0,1,0)

# name: (type,lambda(z),a(z),which coordinate is z,centres,expected gcd)
CASES={
 'node_h8':('node',Z,-s.Rational(1,8),'lambda',(E03,E04),Z),
 'node_h16':('node',Z,-s.Rational(1,16),'lambda',(E03,E04),Z),
 'node_v6':('node',s.Rational(1,6),Z,'a',(E03,E13),Z*(16*Z+1)),
 'node_mixed':('node',(16*Z+1)/(16*Z+2),Z,'a',(E03,E12),Z*(8*Z+1)*(16*Z+1)*(20*Z+1)),
 'cusp_h32':('cusp',Z,-s.Rational(1,32),'lambda',(E03,E04),2*Z+1),
 'cusp_v_half':('cusp',-s.Rational(1,2),Z,'a',(E03,E12),Z*(64*Z+1)),
 'cusp_v_3half':('cusp',-s.Rational(3,2),Z,'a',(E03,E13),Z*(64*Z+1)),
 'cusp_mixed0':('cusp',16*Z/(32*Z+1),Z,'a',(E03,E04),Z*(32*Z+1)*(64*Z+1)*(320*Z+7)),
 'cusp_mixed1':('cusp',1/(64*Z+2),Z,'a',(E03,E12),Z*(32*Z+1)*(64*Z+1)),
 'cusp_aux_h64':('cusp',Z,-s.Rational(1,64),'lambda',(E03,),None),
 'cusp_aux_point':('cusp',-s.Rational(7,6),-s.Rational(7,320),'point',(E04,),None),
}


def fraction(value):
    return s.fraction(s.cancel(value))


def squarefree(value,parameters):
    return s.Poly(value,*parameters,domain=s.QQ).sqf_part().monic()


def construct(kind,parameters,substitution=None):
    _,_,sections,kappa,_=input_chart(kind,0,middle_chart=True)
    if substitution is not None:
        sections=[{key:s.cancel(value.subs(substitution)) for key,value in row.items()}
                  for row in sections]
    denominator=s.lcm([fraction(value)[1] for row in sections for value in row.values()])
    sections=[{key:s.cancel(denominator*value).expand() for key,value in row.items()}
              for row in sections]
    linear=linear_operator(sections,kappa)
    frame=polynomial_kernel(linear,parameters)
    assert frame.shape==(4,20)
    return sections,kappa,frame,denominator


def obstruction(datum,parameters,centre):
    sections,kappa,frame,_=datum
    matrix=s.Matrix(4,4,lambda i,j:sum(centre[k]*frame[j,5*i+k] for k in range(5)))
    determinant=s.factor(matrix.det(method='domain-ge'))
    assert determinant!=0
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
    relations=polynomial_kernel(ordinary,parameters)
    assert relations.shape==(4,40)
    sigma=symmetrizer(relations)
    certificate={}
    kernel=polynomial_kernel(sigma,parameters,certificate=certificate)
    assert kernel.shape==(0,16) and certificate['rank']==16
    certificate['determinant']=s.factor(certificate['determinant'])
    opened=squarefree(determinant*certificate['determinant'],parameters)
    return {'centre':centre,'centre_determinant':determinant,
            'ordinary_shape':[54,40],'ordinary_kernel_dimension':4,
            'full_linear_and_ordinary_coefficient_identities':'PASS',
            'symmetrizer_certificate':certificate,
            'squarefree_open':s.factor(opened.as_expr())}


def generic(kind):
    datum=construct(kind,(LAM,JET))
    answer=obstruction(datum,(LAM,JET),E04)
    # Coordinate centres are singular in this frame; this is an exact
    # symbolic identity and does not assert that all centres are singular.
    F=datum[2]
    assert all(s.Matrix(4,4,lambda i,j:F[j,5*i+k]).det(method='domain-ge')==0
               for k in range(5))
    l,a=LAM,JET
    expected=(a*l*(8*a+1)*(16*a+1)*(6*l-1)*((16*a+2)*l-16*a-1)
              if kind=='node' else
              a*(32*a+1)*(2*l+1)*(2*l+3)*((32*a+1)*l-16*a)*((64*a+2)*l-1))
    assert squarefree(answer['squarefree_open'],(l,a))==squarefree(expected,(l,a))
    answer['all_five_coordinate_centres_singular']=True
    return answer


def analyze_case(name):
    start=time.monotonic()
    kind,l,a,coordinate,centres,expected=CASES[name]
    datum=construct(kind,(Z,),{LAM:l,JET:a})
    den=fraction(l)[1]*fraction(a)[1]
    assert squarefree(den,(Z,)).rem(squarefree(datum[3],(Z,))).is_zero
    certificates=[obstruction(datum,(Z,),centre) for centre in centres]
    polys=[squarefree(item['squarefree_open'],(Z,)) for item in certificates]
    gcd=polys[0]
    for poly in polys[1:]:gcd=s.gcd(gcd,poly).monic()
    if expected is not None:
        assert gcd==squarefree(expected,(Z,))
    answer={'name':name,'kind':kind,'lambda_map':l,'a_map':a,
            'parameter_coordinate':coordinate,'section_denominator':datum[3],
            'certificates':certificates,'squarefree_gcd':s.factor(gcd.as_expr()),
            'seconds':round(time.monotonic()-start,3)}
    print(json.dumps({k:answer[k] for k in ('name','squarefree_gcd','seconds')},default=str),flush=True)
    return answer


def verify_remaining_points(cases):
    covered=[]
    for name,(kind,l,a,coordinate,_,expected) in CASES.items():
        if expected is None:continue
        factors=s.factor_list(expected,Z)[1]
        for factor,_ in factors:
            poly=s.Poly(factor,Z,domain=s.QQ)
            assert poly.degree()==1
            root=-poly.nth(0)/poly.nth(1)
            if (fraction(l)[1]*fraction(a)[1]).subs(Z,root)==0:
                continue
            lp,ap=s.cancel(l.subs(Z,root)),s.cancel(a.subs(Z,root))
            if ap==0 or (kind=='node' and lp==0):
                continue
            found=None
            for other,data in cases.items():
                if data['kind']!=kind:continue
                source=data['parameter_coordinate']
                zp=lp if source=='lambda' else (ap if source=='a' else s.Integer(0))
                lm,am=data['lambda_map'],data['a_map']
                if data['section_denominator'].subs(Z,zp)==0:continue
                if s.cancel(lm.subs(Z,zp)-lp)!=0 or s.cancel(am.subs(Z,zp)-ap)!=0:continue
                for i,cert in enumerate(data['certificates']):
                    value=s.cancel(cert['squarefree_open'].subs(Z,zp))
                    if value!=0:
                        found={'source':name,'source_parameter':root,
                               'lambda':lp,'a':ap,'covered_by':other,
                               'centre':cert['centre'],'nonzero_open_value':value}
                        break
                if found is not None:break
            assert found is not None,(name,root,lp,ap)
            covered.append(found)
    return covered


def verify_component_cover(generic_results):
    equations={}
    for kind in ('node','cusp'):
        product=JET*(LAM if kind=='node' else 1)
        for name,(case_kind,l,a,coordinate,_,expected) in CASES.items():
            if case_kind!=kind or expected is None:continue
            rational=a if coordinate=='lambda' else l
            num,den=fraction(rational)
            assert s.gcd(s.Poly(num,Z),s.Poly(den,Z)).degree()==0
            equation=(fraction(JET-a.subs(Z,LAM))[0] if coordinate=='lambda'
                      else fraction(LAM-l.subs(Z,JET))[0])
            equations[name]=s.factor(equation)
            product*=equation
        assert squarefree(product,(LAM,JET))==squarefree(
            generic_results[kind]['squarefree_open'],(LAM,JET))
    return equations


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    generic_results={kind:generic(kind) for kind in ('node','cusp')}
    equations=verify_component_cover(generic_results)
    results={name:analyze_case(name) for name in CASES}
    covered=verify_remaining_points(results)
    data={'scope':'Uniform scalar exclusion at J=-1/2 for node lambda!=0 and cusp arbitrary lambda, with a!=0',
          'generic':generic_results,'curves':results,'remaining_point_certificates':covered,
          'complete_complement_component_equations':equations,
          'conclusion':'Every permitted point is covered by a necessary-symmetrizer obstruction; all coefficient identities and univariate gcds are exact.'}
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(data,default=str,indent=2)+'\n')
    print('PASS',flush=True)


if __name__=='__main__':main()
