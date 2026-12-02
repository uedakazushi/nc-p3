#!/usr/bin/env python3
"""Exact noncyclic support bounds for the ramified scalar candidates.

2026-12-03 / v1.  All geometric points, not just rational sample points,
are covered by two lines and three points.  The proof first uses the
sixteen cubic minors of L, then restricts the full block [L,N] to its
five line and one conic components.  Inputs are regenerated from the
canonical ramified-scalar constructor; no scratch files are used.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_scalar_base import presentation
from verify_cubic_cone_genus_two_ramified_scalar import input_chart
import cubic_cone_genus_two_coefficients as coefficient_model


def minors_three(matrix,variables,field):
    answer=[]
    for rows in combinations(range(4),3):
        for columns in combinations(range(matrix.cols),3):
            value=s.Poly(matrix.extract(rows,columns).det(),*variables,domain=field)
            value=value.monic().as_expr()
            if value and value not in answer:
                answer.append(value)
    return answer


def original_relations(kind,L,N,Y,parameter,field):
    sections,kappa,_=input_chart(kind,parameter)
    t,U,V=coefficient_model.t,coefficient_model.U,coefficient_model.V
    g=[sum(value*t**k*U**(2-j)*V**j for (j,k),value in row.items())
       for row in sections]
    old=s.Matrix([[sum(value*t**k*U**(1-j)*V**j for (j,k),value in row.items())
                   for row in kappa]])
    substitution=dict(zip(Y,g))
    for matrix in (L,N):
        relation=old*matrix.subs(substitution,simultaneous=True)
        assert all(s.Poly(value,t,U,V,domain=field).is_zero for value in relation)


def analyze(kind):
    data=presentation(kind);L,N,Y=data['L'],data['N'],data['variables']
    field=data['field'];parameter=data['parameter']
    original_relations(kind,L,N,Y,parameter,field)
    a,b,c,d,e=s.symbols('a b c d e');variables=(a,b,c,d,e)
    if kind=='cusp':
        scale,alpha,m,kappa,nu,beta=8,s.Rational(7,8),4,s.Rational(1,2),s.Rational(5,4),s.Rational(9,22)
    else:
        scale,alpha,m,kappa,nu,beta=1,(1-3*s.sqrt(2))/2,2,s.sqrt(2)/2,3*(s.sqrt(2)-1)/4,(3-s.sqrt(2))/2
    change=dict(zip(Y,[a,c/scale-alpha*e,e,d/scale-alpha*b,b]))
    normal=lambda q:s.Poly(q,*variables,domain=field).as_expr()
    L=L.subs(change,simultaneous=True).applyfunc(normal)
    N=N.subs(change,simultaneous=True).applyfunc(normal)
    block=L.row_join(N)
    initial=minors_three(L,variables,field)
    basis=s.groebner(initial,*variables,order='grevlex',domain=field)
    conic=c*c-c*d/m-nu*d*e
    expected=[a*b*(c-d/m),b*(m*a*d+b*c),
              a*d*d+b*c*c+kappa*d*d*e,d*(a*a+a*b/m**2-kappa**2*e*e),
              d*(a+kappa*e)*(c-d/m),d*(m*a*d+b*c+m*kappa*d*e),
              d*conic,b*e*(a-beta*e),b*b*e,
              c*e*(a+kappa*e),b*c*e,e*conic,
              d*e*(a+kappa*e),b*d*e]
    comparison=s.groebner(expected,*variables,order='grevlex',domain=field)
    assert basis==comparison

    # The elementary set-theoretic case split of this basis is written
    # in the accompanying proof.  The following restrictions remove all
    # excess components, including geometric points in field extensions.
    components=[
        ('A',{a:0,c:0,e:0},(b,d),None),
        ('B',{b:-m*m*a,d:m*c,e:0},(a,c),None),
        ('C',{c:0,d:0,e:0},(a,b),a*b*b*(m*m*a+b)),
        ('D',{b:0,d:0,e:0},(a,c),c**4),
        ('E',{b:0,c:0,d:0},(a,e),a*e*e*(a-beta*e)),
        ('K',{b:0,a:-kappa*e},(c,d,e),e**4),
    ]
    certificates=[]
    for name,substitution,remaining,consequence in components:
        restricted=block.subs(substitution,simultaneous=True)
        polynomials=minors_three(restricted,remaining,field)
        if name=='K':
            polynomials.append(conic)
        if consequence is None:
            assert not polynomials
            certificates.append({'component':name,'all_three_minors_zero':True})
            continue
        gb=s.groebner(polynomials,*remaining,order='lex',domain=field)
        assert gb.reduce(consequence)[1]==0
        certificates.append({'component':name,'necessary_polynomial':str(consequence),
                             'groebner_basis':[str(s.factor(q.as_expr())) for q in gb.polys]})

    points=[(1,0,0,0,0),(0,0,0,0,1),(beta,0,0,0,1)]
    for point in points:
        value=block.subs(dict(zip(variables,point))).to_DM().convert_to(field)
        assert len(value.rref()[1])<=2
    return {
        'version':1,'date':'2026-12-03','kind':kind,'parameter':str(parameter),
        'coordinates':['a=Y0','b=Y4',f'c={scale}*(Y1+({alpha})*Y2)',
                       f'd={scale}*(Y3+({alpha})*Y4)','e=Y2'],
        'constants':{key:str(value) for key,value in zip(('m','kappa','nu','beta'),(m,kappa,nu,beta))},
        'all_original_relation_identities':'PASS',
        'linear_three_minors':len(initial),
        'linear_groebner_basis':[str(s.factor(q.as_expr())) for q in basis.polys],
        'restrictions':certificates,
        'lines':[['a','c','e'],[str(b+m*m*a),str(d-m*c),'e']],
        'isolated_points':[[str(value) for value in point] for point in points],
        'conclusion':'The geometric rank-at-most-two locus of [L,N] is exactly these two skew lines and three points.  The noncyclic locus of the generated module is contained in this set.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path)
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    args=parser.parse_args();kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'version':1,'date':'2026-12-03','results':[analyze(kind) for kind in kinds]}
    if args.json:
        args.json.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: ramified scalar noncyclic supports lie in two lines and three points.')


if __name__=='__main__':
    main()
