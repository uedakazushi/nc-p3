#!/usr/bin/env python3
"""Exact whole-family opposite symmetries for an external AS top tensor.

JSON: tensor (256 coefficients), parameters, opposite_diagonal (four
nonzero constants), nakayama_exponents (four integers). Default coefficient
field Q(a), a primitive eighth root. Source AS over its stated whole domain
is an external hypothesis. Polynomial identities include special values;
generic ranks do not certify AS or special-fiber ranks. No source table is
stored here. A constant nonzero coefficient certifies a nonzero tensor at
every parameter value, including the values omitted from the source AS set.
"""
import argparse
import json
from itertools import product
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def certificate(data):
    x=sp.Symbol('_cyclotomic_variable')
    order=data.get('cyclotomic_order',8)
    root=sp.CRootOf(sp.cyclotomic_poly(order,x),0)
    base=sp.QQ.algebraic_field(root)
    parameters=[sp.Symbol(p) for p in data.get('parameters',[])]
    field=base.frac_field(*parameters) if parameters else base
    names={data.get('root_symbol','a'):root,**{str(p):p for p in parameters}}
    def parse(v):
        expr=sp.sympify(v,locals=names)
        assert not expr.has(sp.Float)
        return field.from_sympy(expr)
    def constant(v):
        if not parameters:return True
        return (len(v.numer.terms())<=1 and
                all(all(n==0 for n in m) for m,c in v.numer.terms()) and
                all(all(n==0 for n in m) for m,c in v.denom.terms()))
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    w=list(map(parse,data['tensor']));assert len(w)==256
    if parameters:
        assert all(all(all(n==0 for n in m)for m,c in v.denom.terms())for v in w)
    assert any(v and constant(v) for v in w)
    d=list(map(parse,data['opposite_diagonal']))
    assert len(d)==4 and all(v and constant(v)for v in d)
    nu=[parse(data.get('root_symbol','a')+'**'+str(n))for n in data['nakayama_exponents']]
    assert len(nu)==4
    assert all(w[index[q[-1:]+q[:-1]]]==-nu[q[-1]]*v for q,v in zip(words,w))
    moved=[v*d[q[2]]*d[q[3]]for q,v in zip(words,w)]
    for q,v in zip(words,moved):
        assert v==moved[index[q[2],q[1],q[0],q[3]]]
        assert v==moved[index[q[0],q[3],q[2],q[1]]]
    def rank(ordering):
        values=[moved[index[tuple(q[ordering.index(j)]for j in range(4))]]for q in words]
        matrix=DomainMatrix([values[j:j+16]for j in range(0,256,16)],(16,16),field)
        return matrix.rank()
    ranks=[rank(o)for o in [(0,1,2,3),(1,2,3,0),(0,2,1,3)]]
    assert ranks==[6,6,8]
    return {'field':str(field),'polynomial_family':True,'constant_nonzero_top_coefficient':True,
            'invertible_constant_changes_at_positions':[2,3],
            'all_256_coefficients_fixed_by_both_opposite_swaps':True,
            'generic_adjacent_and_opposite_ranks':ranks,
            'all_parameter_values_and_cyclotomic_conjugates':True,
            'scope':'Exact whole-family positive base change. All-degree AS and special-fiber ranks are separate source inputs; component membership uses the all-bisymmetric-AS closure theorem.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
