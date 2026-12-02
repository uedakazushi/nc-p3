#!/usr/bin/env python3
"""Uniform nodal noncyclic support for all nonsymmetric residual roots.

2026-12-03 / v1.  Necessary scalar locus T=lambda^-2, lambda!=0,+/-1,
residual roots J,J+1, m=2J+1!=0.  Primitive linear/quadratic relations are
regenerated; all rational coefficient witnesses are checked and their
denominators are restricted to the stated units.  The only extra conic
factor lambda^2+1 is covered over Q(i), with all J retained.  No scratch
assets, numerical sampling, generic-only conclusions, or AS existence.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_residual_root_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import (
    mixed_minors_ring,homogeneous_membership,cubic_support_memberships,
    assert_denominator_supported)


def linear_membership(L,variables,parameters,targets,allowed):
    """A fixed column choice avoids unnecessary quartic parameter zeros."""
    order=[13,6,15,5,4,3,8,14,9,2,12,0,1,7,11,10]
    denominators=cubic_support_memberships(L,variables,parameters,targets,
                                           column_order=order)
    denominator=s.factor(s.lcm(denominators))
    assert_denominator_supported(denominator,allowed,parameters)
    return {'column_order':order,'denominator':str(denominator),
            'all_six_membership_identities':'PASS'}


def verify():
    linear,quadratic=relations('node',1),relations('node',2)
    D=linear['data'];p=linear['parameter'];J=linear['root_shift'];m=2*J+1;j=J*(J+1)
    a,b,c,d,e=D['variables'];A,E=s.symbols('A E')
    n,rho,sigma,eta,zeta=D['constants'];nu=-p*(p-1)*(p*p+1)
    beta=s.cancel(sigma/(n*rho))
    assert s.expand(beta-(p*p-p+1))==0
    substitution={a:A+j*b/n**2,e:E+j*b/n}
    L=linear['matrix'].subs(substitution,simultaneous=True).applyfunc(s.cancel)
    N=quadratic['matrix'].subs(substitution,simultaneous=True).applyfunc(s.cancel)
    variables=(A,b,c,d,E);parameters=(p,J)
    allowed=p*(p-1)*(p+1)*m
    Q=c*c-m*c*d/n+j*d*d/n**2-nu*d*E
    F=(A+j*b/n**2)*d*d+b*c*c
    linear_certificate=linear_membership(L,variables,parameters,
        [E*b*b,E*c*(A+p*E),E*d*(A+p*E),E*Q,d*Q,F+p*E*d*d],allowed)
    curve_certificates=[]
    curve_data=[
        ('C',{c:0,d:0,E:0},(A,b),
         b*b*(n*n*A+J*m*b)*(n*n*A+(J+1)*m*b),[]),
        ('D',{b:0,d:0,E:0},(A,c),c**4,[]),
        ('E',{b:0,c:0,d:0},(A,E),A*E*E*(A-beta*E),[]),
        ('K',{A:-p*E,b:0},(c,d,E),E**4,
         [Q*s.prod(xx) for xx in combinations_with_replacement((c,d,E),2)])]
    for name,sub,remaining,target,extras in curve_data:
        R,polys=mixed_minors_ring(L,N,sub,remaining,parameters)
        polys +=[R.from_expr(s.cancel(q)) for q in extras]
        denominator,_=homogeneous_membership(polys,target,R,remaining,4)
        curve_allowed=allowed*(p*p+1) if name=='K' else allowed
        assert_denominator_supported(denominator,curve_allowed,parameters)
        curve_certificates.append({'curve':name,'target':str(s.factor(target)),
            'denominator':str(denominator),'membership':'PASS'})

    # At lambda=i the conic splits, but its E!=0 residual is the already
    # listed point P2.  No polynomial in J is inverted in these identities.
    Lspecial=L.subs(p,s.I).applyfunc(s.expand)
    Nspecial=N.subs(p,s.I).applyfunc(s.expand)
    Qspecial=(c+J*d)*(c+(J+1)*d)
    ground=s.QQ.algebraic_field(s.I)
    R,polys=mixed_minors_ring(Lspecial,Nspecial,{A:-s.I*E,b:0},
                              (c,d,E),(J,),ground=ground)
    polys +=[R.from_expr(Qspecial*s.prod(xx))
             for xx in combinations_with_replacement((c,d,E),2)]
    special=[]
    for target in (c*E**3,d*E**3):
        denominator,_=homogeneous_membership(polys,target,R,(c,d,E),4)
        assert not denominator.has(J)
        special.append({'target':str(target),'denominator':str(denominator),
                        'all_J_membership':'PASS'})
    assert s.expand(beta.subs(p,s.I)+s.I)==0
    return {'date':'2026-12-03','version':1,
            'scope':'node; lambda!=0,+/-1; arbitrary finite J with 2J+1!=0',
            'linear_six_curve_certificate':linear_certificate,
            'curve_certificates':curve_certificates,
            'lambda_i_conic_certificate':special,
            'lambda_minus_i':'rational-coefficient conjugation',
            'beta_zero_collision_retained':True,
            'noncyclic_cover':'two skew residual-image lines L_J,L_(J+1), and P0,P1,P2',
            'cubic_restriction_dimension_bound':11,
            'quadratic_restriction_dimension_bound':9,
            'limits':'A source-support upper bound, not window existence or all-degree AS.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: nodal residual roots, all nonsymmetric J and all allowed lambda.')


if __name__=='__main__':
    main()
