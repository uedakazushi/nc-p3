#!/usr/bin/env python3
"""All residual-root shifts on the cusp rho=0 branch.

2026-12-03 / v1.  T=-1/5, all J including -1/2.  Verifies a three-line
and one-point noncyclic cover.  The rank<=1 source locus is contained
in {c=d=0}; no source two-generator assertion is made at m=0.
All relation columns come from original coefficient identities.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_residual_root_relations import relations,simplified_cusp_linear,verify_cusp_source_bound


def cubic_memberships(L,variables,J,targets):
    polys=[s.expand(L.extract(rr,cc).det()) for rr in combinations(range(4),3)
           for cc in combinations(range(4),3)]
    monomials=[s.prod(variables[j] for j in inds)
               for inds in combinations_with_replacement(range(5),3)]
    matrix=s.Matrix([[s.Poly(q,*variables).coeff_monomial(mon) for q in polys] for mon in monomials])
    result=[];field=s.QQ.frac_field(J)
    for target in targets:
        vector=s.Matrix([s.Poly(target,*variables).coeff_monomial(mon) for mon in monomials])
        reduced,pivots=matrix.row_join(vector).to_DM().convert_to(field).rref()
        assert matrix.cols not in pivots
        reduced=reduced.to_Matrix();coefficients=s.zeros(matrix.cols,1)
        for i,col in enumerate(pivots):coefficients[col]=reduced[i,matrix.cols]
        assert (matrix*coefficients-vector).applyfunc(s.cancel).is_zero_matrix
        denominator=s.factor(s.lcm([s.denom(s.cancel(q)) for q in coefficients]))
        assert not denominator.has(J)
        result.append({'target':str(s.factor(target)),'denominator':str(denominator),
                       'all_J_membership':'PASS'})
    return result


def mixed_minors(L,N,substitution,remaining,J):
    linear=L.subs(substitution,simultaneous=True)
    quadratic=N.subs(substitution,simultaneous=True)
    polynomials=set()
    for rows in combinations(range(4),3):
        for columns in combinations(range(4),2):
            for j in range(quadratic.cols):
                block=linear[:,columns].row_join(quadratic[:,j])
                value=s.factor(block[list(rows),:].det())
                if value:
                    # Only a rational nonzero content is removed; no parameter
                    # factor is divided out, so every J remains covered.
                    _,primitive=s.Poly(value,*remaining,J,domain=s.QQ).primitive()
                    polynomials.add(primitive.as_expr())
    return sorted(polynomials,key=s.default_sort_key)


def verify():
    linear=relations('cusp',1);quadratic=relations('cusp',2)
    data=linear['data'];T,J=data['tau'],data['root_shift'];a,b,c,d,e=data['variables']
    simplified,normal_variables=simplified_cusp_linear(linear)
    source=verify_cusp_source_bound(linear,quadratic)
    A,E=s.symbols('A E');j=J*(J+1);m=2*J+1
    sub={T:-s.Rational(1,5),a:A+625*j*b,e:E+25*j*b}
    L=linear['matrix'].subs(sub,simultaneous=True).applyfunc(s.factor)
    N=quadratic['matrix'].subs(sub,simultaneous=True).applyfunc(s.factor)
    variables=(A,b,c,d,E)
    Q=c*c-25*m*c*d+625*j*d*d+18*E*d
    F=(A+625*j*b)*d*d+b*c*c
    targets=[E*E*b,E*c*(A-5*E),E*d*(A-5*E),E*Q,d*Q,F-5*E*d*d]
    memberships=cubic_memberships(L,variables,J,targets)
    branches=[('L_J',{A:-625*J*m*b,c:25*J*d,E:0},(b,d),[],None),
              ('L_J_plus_1',{A:-625*(J+1)*m*b,c:25*(J+1)*d,E:0},(b,d),[],None),
              ('C',{c:0,d:0,E:0},(A,b),[],None),
              ('D',{b:0,d:0,E:0},(A,c),[],c**4),
              ('E_axis',{b:0,c:0,d:0},(A,E),[],A*E**3),
              ('K_E1',{A:5,b:0,E:1},(c,d),[Q.subs(E,1)],s.Integer(1))]
    restrictions=[]
    for name,substitution,remaining,extra,target in branches:
        polys=mixed_minors(L,N,substitution,remaining,J)
        if target is None:
            assert not polys
            restrictions.append({'branch':name,'all_mixed_minors_zero':'PASS'})
        else:
            basis=s.groebner(polys+extra,*remaining,J,order='grevlex')
            assert basis.reduce(target)[1]==0
            restrictions.append({'branch':name,'consequence':str(target),
                                 'groebner_basis':list(map(str,basis)),
                                 'no_parameter_localization':'PASS'})
    return {'date':'2026-12-03','version':1,
            'scope':'Cusp T=-1/5, lambda=3, arbitrary residual-root shift J including -1/2',
            'source_bound_on_m_nonzero':source,
            'source_rank_at_most_one_locus_contained_in_c_d_zero':'Verified by the simplified four linear columns and the stated direct proof; no global mu<=2 at m=0.',
            'linear_minor_memberships':memberships,'restriction_certificates':restrictions,
            'noncyclic_cover':['L_J','L_(J+1)','C={c=d=E=0}','P1=[0:0:0:0:1]'],
            'cubic_condition_bound':11,'quadric_condition_bound':8,
            'all_centre_consequence':'Together with the two independent cubic annihilators and the centre-evaluation lemma, every actual centre is excluded.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: rho-zero residual-root family, every J, noncyclic cover and source bounds.')

if __name__=='__main__':main()
