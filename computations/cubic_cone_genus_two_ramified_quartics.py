#!/usr/bin/env python3
"""Compact quartics and an odd-rank remainder syzygy, in both scalar cases.

2026-12-03 / v1.  The constructor verifies the original input identities
and independence of the four quartics modulo linear multiples of F.
It does not assert independence of their quadratic projection remainders.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_coefficients as coefficient_model
from verify_cubic_cone_genus_two_ramified_scalar import input_chart


def model(kind='cusp',verify=True):
    field=s.QQ if kind=='cusp' else s.QQ.algebraic_field(s.sqrt(2))
    parameter=s.Rational(1,4) if kind=='cusp' else s.sqrt(2)/2
    if kind=='cusp':
        scale,alpha=8,s.Rational(7,8)
        n,h_a,h_b,h_c,h_d=4,11,18,4,4
    else:
        scale,alpha=1,(1-3*s.sqrt(2))/2
        n,h_a,h_b,h_c,h_d=2,(1+s.sqrt(2))/2,(1+2*s.sqrt(2))/2,3,2
    a,b,c,d,e=s.symbols('a b c d e');variables=(a,b,c,d,e)
    normal=lambda q:s.Poly(q,*variables,domain=field).as_expr()
    F=a*d*d+b*c*c
    K=n*n*a*a-a*b-n*h_c*a*e+h_d*e*e
    L=n*h_a*a*e-h_b*e*e
    H=(2*n*a-h_c*e)*d+h_a*b*e
    ell=n*h_a*a-h_b*e
    G=[d*d*K+b*d*L+b*c*H,
       c*d*K+b*c*L-a*d*H,
       c*c*K-a*d*L-a*c*H,
       -ell*(d*K+b*L)-h_a*a*b*H+b*c*(h_a*K-ell*(2*n*a-h_c*e))]
    G=list(map(normal,G))
    syzygies=s.Matrix([[-c,d,0,0],[a,0,b,0],[0,-c,d,0],
                       [h_a*a,ell,0,c],[ell,-h_a*b,0,d]])
    gb=s.groebner([F],*variables,domain=field)
    rhs=[]
    for value in syzygies*s.Matrix(G):
        quotients,remainder=gb.reduce(s.expand(value))
        assert remainder==0
        rhs.append(quotients[0] if quotients else s.Integer(0))
    if verify:
        sections,_,_=input_chart(kind,parameter)
        t,U,V=coefficient_model.t,coefficient_model.U,coefficient_model.V
        original=[sum(value*t**k*U**(2-j)*V**j for (j,k),value in row.items())
                  for row in sections]
        adapted=[original[0],original[4],scale*(original[1]+alpha*original[2]),
                 scale*(original[3]+alpha*original[4]),original[2]]
        substitution=dict(zip(variables,adapted))
        for value in [F]+G:
            assert s.Poly(value.subs(substitution,simultaneous=True),t,U,V,domain=field).is_zero
        monomials=[s.prod(variables[i] for i in indices)
                   for indices in combinations_with_replacement(range(5),4)]
        matrix=s.Matrix([[s.Poly(value,*variables,domain=field).coeff_monomial(mon)
                          for mon in monomials] for value in G+[x*F for x in variables]])
        assert len(matrix.to_DM().convert_to(field).rref()[1])==9
    return {'kind':kind,'variables':variables,'field':field,'parameter':parameter,
            'coordinate_scale':scale,'coordinate_alpha':alpha,
            'constants':(n,h_a,h_b,h_c,h_d),'F3':F,'quartics':G,
            'ell':ell,'linear_syzygies':syzygies,'syzygy_quotients':rhs}


def quadratic_remainder_numerators(data,centre,chart=4):
    """Return F(centre)^2 times the z^2 remainders, on Y_chart=0."""
    X=data['variables'];centre=tuple(map(s.sympify,centre))
    assert len(centre)==5 and centre[chart]!=0
    substitution=dict(zip(X,centre));F=data['F3']
    f3=s.expand(F.subs(substitution,simultaneous=True));assert f3!=0
    f2=sum(x*F.diff(x).subs(substitution,simultaneous=True) for x in X)
    f1=sum(x*y*F.diff(x,y).subs(substitution,simultaneous=True)
           for x in X for y in X)/2
    answer=[]
    for G in data['quartics']:
        g4=G.subs(substitution,simultaneous=True)
        g3=sum(x*G.diff(x).subs(substitution,simultaneous=True) for x in X)
        g2=sum(x*y*G.diff(x,y).subs(substitution,simultaneous=True)
               for x in X for y in X)/2
        value=f3*f3*g2-f3*g4*f1-f3*g3*f2+g4*f2*f2
        answer.append(s.expand(value.subs(X[chart],0)))
    return answer,tuple(x for i,x in enumerate(X) if i!=chart),f3


def remainder_syzygy(data,centre):
    """A linear syzygy of the four quadratic remainders, before a chart."""
    a,b,c,d,e=data['variables'];ca,cb,cc,cd,ce=map(s.sympify,centre)
    n,h_a,h_b,_,_=data['constants']
    ell=n*h_a*a-h_b*e;ell_c=n*h_a*ca-h_b*ce
    left=s.Matrix([[-ell_c,-h_a*cd,h_a*cb,cd,-cc]])
    assert (left*data['linear_syzygies'].subs(dict(zip(data['variables'],centre)),
                                             simultaneous=True)).applyfunc(s.expand).is_zero_matrix
    row=s.Matrix([[ell_c*c-cc*ell,
                   cd*ell+h_a*cc*b-h_a*cb*c-ell_c*d,
                   h_a*(cb*d-cd*b),cd*c-cc*d]])
    assert (row-left*data['linear_syzygies']).applyfunc(s.expand).is_zero_matrix
    return row


def verify(kind):
    data=model(kind);n,h_a,h_b,_,_=data['constants']
    # This expensive reconstruction belongs to the full verifier, not model().
    from cubic_cone_genus_two_ramified_scalar_base import presentation
    original=presentation(kind)
    a,b,c,d,e=data['variables'];scale=data['coordinate_scale'];alpha=data['coordinate_alpha']
    change=dict(zip(original['variables'],[a,c/scale-alpha*e,e,d/scale-alpha*b,b]))
    linear=original['L'].subs(change,simultaneous=True)
    determinant=linear.to_DM().convert_to(data['field'].poly_ring(a,b,c,d,e)).det().as_expr()
    determinant_scale=1024 if kind=='cusp' else 4
    determinant_e=32 if kind=='cusp' else 6+4*s.sqrt(2)
    assert s.Poly(determinant_scale*determinant-data['quartics'][0]
                  -data['F3']*(b+determinant_e*e),a,b,c,d,e,
                  domain=data['field']).is_zero
    ca,cb,cc,cd,ce=s.symbols('A B C D E');centre=(ca,cb,cc,cd,ce)
    ell_c=n*h_a*ca-h_b*ce
    # Coefficient matrix of the four syzygy entries in ell,b,c,d.
    T=s.Matrix([[-cc,0,ell_c,0],[cd,h_a*cc,-h_a*cb,-ell_c],
                [0,-h_a*cd,0,h_a*cb],[0,0,cd,-cc]])
    assert s.expand(T.det())==0
    minor_c=s.expand(T.extract([0,1,3],[0,1,3]).det())
    minor_d=s.expand(T.extract([1,2,3],[0,1,2]).det())
    assert s.expand(minor_c-h_a*cc**3)==0
    assert s.expand(minor_d+h_a*cd**3)==0
    assert h_a!=0 and n*h_a!=0
    centre=(ca,cb,cc,cd,1)
    Q,X,f=quadratic_remainder_numerators(data,centre)
    syzygy=remainder_syzygy(data,centre).subs(data['variables'][4],0)
    value=s.Poly((syzygy*s.Matrix(Q))[0],*X,ca,cb,cc,cd,domain=data['field'])
    assert value.is_zero
    return {'kind':kind,'constants':[str(q) for q in data['constants']],
            'original_cubic_and_quartic_relations':'PASS',
            'linear_determinant_identity':{
                'scale':determinant_scale,'cubic_multiple':str(b+determinant_e*e),
                'identity':'scale*det(L)=G0+F*(cubic_multiple)'},
            'quartics_mod_linear_cubic_multiples_rank':4,
            'mod_cubic_linear_syzygies':'PASS',
            'quadratic_remainder_syzygy':'PASS',
            'syzygy_four_minor':'0',
            'specified_three_minors':[str(minor_c),str(minor_d)],
            'rank_conclusion':'The linear remainder syzygy has rank exactly3 wherever F(centre) is nonzero.',
            'scope_of_remainder_rank':'No unconditional all-centre rank constancy is asserted. Under an actual window, the separately proved source-fibre bound forces independence and hence a contradiction.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path)
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    args=parser.parse_args();kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'version':1,'date':'2026-12-03','results':[verify(kind) for kind in kinds]}
    if args.json:args.json.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: compact quartics and rank-three linear remainder syzygies.')


if __name__=='__main__':
    main()
