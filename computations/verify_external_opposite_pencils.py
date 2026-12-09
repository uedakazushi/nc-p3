#!/usr/bin/env python3
"""Exact determinant divisors of the two opposite kernel pencils.

External JSON: tensor[256], cyclotomic_order, root_symbol. The whole tensor
stays external. This certifies finite linear algebra over Q(zeta_n), not
AS regularity or membership in any component. Divisor multiplicities are
computed on P1, including infinity; irreducible factors are not mistaken
for individual geometric points.
"""
import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM


def certificate(data):
    z=sp.Symbol(data['root_symbol'])
    root=sp.CRootOf(sp.cyclotomic_poly(data['cyclotomic_order'],z),0)
    field=sp.QQ.algebraic_field(root)
    @cache
    def parse(value):
        expr=sp.sympify(value,locals={str(z):z})
        assert not expr.has(sp.Float)
        numerator,denominator=sp.fraction(sp.cancel(expr))
        def evaluate(part):
            answer=field.zero
            for c in sp.Poly(part,z,domain=sp.QQ).all_coeffs():
                answer=answer*field.unit+field.convert(c)
            return answer
        return evaluate(numerator)/evaluate(denominator)
    w=list(map(parse,data['tensor']));assert len(w)==256
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    def matrix(order):
        entries=[w[index[tuple(q[order.index(j)]for j in range(4))]]for q in words]
        return DM([entries[j:j+16]for j in range(0,256,16)],(16,16),field).to_sparse()
    assert matrix((0,1,2,3)).rank()==matrix((1,2,3,0)).rank()==6
    M=matrix((0,2,1,3));assert M.rank()==14
    x=sp.Symbol('_pencil_parameter');ring=field.poly_ring(x);parameter=ring.gens[0]
    divisors=[]
    for A in [M.transpose(),M]:
        N=A.nullspace().to_list();assert len(N)==2
        pencil=DM([[ring.convert(N[0][4*a+b],field)+parameter*
                    ring.convert(N[1][4*a+b],field)for b in range(4)]
                   for a in range(4)],(4,4),ring)
        determinant=pencil.det();assert determinant
        factors=determinant.sqf_list()[1]
        multiplicities=[m for factor,m in factors for _ in range(factor.degree())]
        if determinant.degree()<4:multiplicities.append(4-determinant.degree())
        assert sum(multiplicities)==4
        divisors.append(sorted(multiplicities))
    if 'expected_multiplicities' in data:assert divisors==data['expected_multiplicities']
    return {'field':'Q(zeta%s)'%data['cyclotomic_order'],'adjacent_ranks':[6,6],
            'opposite_rank':14,'kernel_dimensions':[2,2],
            'projective_determinant_divisor_multiplicities':divisors,
            'includes_infinity':True,
            'scope':'Invariant under four-position basis changes and changes of pencil basis. No component or AS conclusion is inferred.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
