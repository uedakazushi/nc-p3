#!/usr/bin/env python3
"""Uniform two-generator source bound for all nonsymmetric nodal roots.

2026-12-03 / v1.  lambda!=0,+/-1 and m=2J+1!=0; no other polynomial
in J is inverted.  Original linear relations restrict rank-one points
to lambda^2=-1, [-lambda:0:0:0:1].  Two explicit original-generator
relations have a constant nonzero minor there for every J.
Requires the shared residual_root_relations constructor and SymPy.
No full quadratic presentation, flatness, self-duality or AS assertion.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_residual_root_relations import relations


def simplified_node_linear(linear):
    data=linear['data'];assert data['kind']=='node'
    l,J=data['parameter_symbol'],data['root_shift']
    a,b,c,d,e=data['variables'];A,E=s.symbols('A E')
    n=l**-2;m=2*J+1;j=J*(J+1)
    change=s.eye(4);change[2,1]=2;change[2,3]=1
    L=linear['matrix']
    actual=(-change*L[:,1]).row_join(-change*L[:,3]/l**2)
    actual=actual.row_join(change*L[:,2]).row_join(change*L[:,0])
    actual=actual.subs({a:A+j*b/n**2,e:E+j*b/n},simultaneous=True)
    R1=s.Matrix([d,0,0,-c])
    R2=s.Matrix([m*b,0,(n-1)*E,n*A-E])
    R3=s.Matrix([0,-l*l*b,(l-1)*d,l*((-l*l+l+1)*b+d)])
    R4=s.Matrix([
        -m*l*l*b+l*(l+1)*c-m*l**3*d,
        l**3*(A+l*E+j*l**3*(l+1)*b),
        (l-1)*(m*l**3*c-(l+1)*(l**4-l*l-1)*E-j*l**4*(l+1)*d),
        (l+1)*(A*(l**3-2*l*l+l-1)+j*l**5*(l*l-l-1)*b),
    ])
    expected=R1.row_join(R2).row_join(R3).row_join(R4)
    assert (actual-expected).applyfunc(s.cancel).is_zero_matrix
    special=expected.subs({A:-l,b:0,c:0,d:0,E:1}).extract((2,3),(1,3)).det()
    assert s.factor(special+(l-1)**2*(l+1)**2*(l*l+1))==0
    return expected,(A,b,c,d,E)


def exceptional_relations(data):
    """Original-generator relations, valid on lambda^2+1=0 for every J."""
    l,J=data['parameter_symbol'],data['root_shift']
    a,b,c,d,e=data['variables'];m=2*J+1;j=J*(J+1)
    P=s.Matrix([m*b,0,a-e-2*j*b,-a-e])
    Q=s.Matrix([
        4*m*a*b-a*c+m*l*a*d+l*c*e+2*j*l*b*c,
        (1-l)*a**2,
        (1-l)*a*(a+m*(l-1)*c-4*e-2*(3+l)*j*b),
        3*(l-1)*a**2+2*j*a*(2*b+l*d),
    ])
    return P,Q


def verify_node_source_bound(linear=None):
    linear=linear or relations('node',1)
    simplified_node_linear(linear)
    data=linear['data'];L=linear['matrix']
    l,J=data['parameter_symbol'],data['root_shift']
    a,b,c,d,e=data['variables'];m=2*J+1

    # These three implications successively force b=d=c=0 at rank <=1.
    assert s.factor(L.extract((0,1),(2,3)).det()+m*l**4*b**2)==0
    assert s.factor(L.extract((0,2),(1,2)).det().subs(b,0)-d**2)==0
    assert s.factor(L.extract((0,2),(0,1)).det().subs({b:0,d:0})
                    +l*(l+1)*c**2)==0

    line=L.subs({b:0,c:0,d:0})
    assert s.factor(line.extract((1,2),(0,3)).det()
                    -l**3*(a+l*e)*(a-e))==0
    assert s.factor(line.extract((1,3),(0,3)).det()
                    +l**3*(a+l*e)*(a-l*l*e))==0
    # If a+l*e !=0, both a=e and a=l^2*e hold, contradicting
    # projective nonzeroness and l^2!=1.  Hence e!=0 and a=-l*e.
    candidate={a:-l,b:0,c:0,d:0,e:1}
    last=s.factor(L.extract((2,3),(0,3)).det().subs(candidate))
    assert s.factor(last+l*l*(l-1)**2*(l+1)**2*(l*l+1))==0
    # The shifted A,E coordinates coincide with a,e on this candidate.
    assert s.cancel(data['A_J'].subs(candidate)+l)==0
    assert s.cancel(data['E_J'].subs(candidate)-1)==0

    P,Q=exceptional_relations(data)
    extra=s.factor(P.row_join(Q).extract((1,2),(0,1)).det().subs(candidate))
    assert s.rem(s.expand(extra+2),l*l+1,l)==0
    # Verify the original polynomial identities on both points of the
    # entire exceptional parameter scheme, retaining symbolic J.
    t,U,V=data['source_variables']
    for root in (s.I,-s.I):
        inputs=[s.expand(g.subs(l,root)) for g in data['inputs_J']]
        substitution=dict(zip(data['variables'],inputs))
        kernel=s.Matrix(data['old_kernel'])
        for vector in (P,Q):
            specialized=vector.subs(l,root).subs(substitution,simultaneous=True)
            value=(kernel.T*specialized)[0]
            assert s.Poly(s.expand(value),t,U,V,J,extension=s.I).is_zero
        assert s.expand(extra.subs(l,root))==-2
    return {
        'date':'2026-12-03','version':1,'kind':'node',
        'domain':'lambda!=0,+/-1; m=2J+1!=0; all geometric source points',
        'source_fibre_dimension_bound':2,
        'linear_relation_original_identities':'PASS',
        'successive_rank_one_minors':[
            '-m*lambda^4*b^2','d^2 after b=0',
            '-lambda*(lambda+1)*c^2 after b=d=0'],
        'last_linear_minor':str(last),
        'rank_one_candidate_parameter':'lambda^2=-1',
        'rank_one_candidate_coordinates':['-lambda','0','0','0','1'],
        'candidate_same_in_shifted_A_E_coordinates':True,
        'extra_minor_rows':[1,2],'extra_minor_columns':[0,1],
        'extra_minor_value':'-2 modulo lambda^2+1',
        'explicit_exceptional_linear_relation':[str(q) for q in P],
        'explicit_exceptional_quadratic_relation':[str(q) for q in Q],
        'exceptional_original_input_identities_for_both_roots_and_all_J':'PASS',
        'additional_J_polynomials_inverted':[],
        'limits':'m=0 is excluded from the rank bound. No claim of a full quadratic presentation, self-duality, realizability or AS regularity.',
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    result=verify_node_source_bound()
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all nonsymmetric nodal residual roots have source fibre dimension at most two.')


if __name__=='__main__':
    main()
