#!/usr/bin/env python3
"""Verify a central right twist of an externally supplied CY tensor.

JSON fields: tensor[256], parameters, twist_diagonal[4], central_vector[4].
Coefficients belong to Q(i)(parameters). This proves rational identities
on the generic parameter domain. All-degree AS and extension over every
AS boundary require separate source and closure arguments. No external
coefficient table is retained.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def certificate(data):
    parameters=[sp.Symbol(s)for s in data['parameters']]
    field=sp.QQ_I.frac_field(*parameters) if parameters else sp.QQ_I
    def parse(v):
        expr=sp.sympify(v)
        assert not expr.has(sp.Float)
        return field.from_sympy(expr)
    w=list(map(parse,data['tensor']));assert len(w)==256
    diagonal=list(map(parse,data['twist_diagonal']))
    central=list(map(parse,data['central_vector']))
    assert len(diagonal)==len(central)==4 and any(central)
    assert all(d**4==field.one for d in diagonal)
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    assert all(w[index[q[1:]+q[:1]]]==-w[j]for j,q in enumerate(words))
    assert all(w[j]*(sp.prod(diagonal[a]for a in q)-field.one)==field.zero
               for j,q in enumerate(words))
    moved=[w[j]*sp.prod(diagonal[a]**(-position)for position,a in enumerate(q))
           for j,q in enumerate(words)]
    assert all(moved[index[q[1:]+q[:1]]]==-moved[j]for j,q in enumerate(words))
    def matrix(rows):
        return DomainMatrix(rows,(len(rows),len(rows[0])),field).to_sparse()
    first=matrix([moved[j:j+16]for j in range(0,256,16)])
    assert first.rank()==6
    vectors=[]
    for a in range(4):
        vectors.append([central[i]*(j==a)-central[j]*(i==a)
                        for i,j in product(range(4),repeat=2)])
    commutators=matrix(vectors).transpose()
    assert commutators.rank()==3
    assert first.hstack(commutators).rank()==6
    return {'field':str(field),'source_CY':True,'twist_fourth_power':'identity',
            'top_character':'1','twisted_CY':True,'adjacent_rank':6,
            'central_commutator_dimension':3,
            'central_vector':data['central_vector'],
            'scope':'Rational identities; source AS and all-AS-boundary extension are separate mathematical inputs.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
