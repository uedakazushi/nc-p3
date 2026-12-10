#!/usr/bin/env python3
"""Compare an external opposite carrier with the public completed Ore family.

The exact coefficient field is Q(rho,A,f,h), localized only at rho*A.
The external source uses order x,y,p,q and d=rho**2. No source relation
table is retained here. Four periodic basis changes are verified on every
quadratic edge, including f=0 or h=0. AS regularity and the source closure
are separate inputs; the output is an indexed isomorphism certificate.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp


def certificate(data):
    assert len(data['parameters']) == 4
    rho,A,f,h = pars = tuple(sp.Symbol(v) for v in data['parameters'])
    assert len(set(pars)) == 4
    names = {str(v):v for v in pars}
    def parse(value):
        v = sp.cancel(sp.sympify(value,locals=names))
        assert not v.has(sp.Float) and v.free_symbols <= set(pars)
        return v
    def unit(value):
        for part in sp.fraction(sp.cancel(value)):
            poly = sp.Poly(part,*pars,domain=sp.QQ)
            assert not poly.is_zero
            for var in (rho,A):
                divisor = sp.Poly(var,*pars,domain=sp.QQ)
                while poly.degree(var)>0 and poly.rem(divisor).is_zero:
                    poly = poly.exquo(divisor)
            assert poly.total_degree()==0
    R = sp.Matrix([[parse(v) for v in row] for row in data['relations']])
    assert R.shape == (6,16)
    for v in R:unit(sp.denom(v))
    B = sp.diag(sp.eye(2),sp.Matrix([[1,-A/rho],[1,A/rho]]))
    permutation = [1,2,0,3]
    P = sp.zeros(4)
    for old,new in enumerate(permutation):P[new,old]=1
    bases = [P*B*sp.diag((-1)**(j*(j-1)//2),
                        (-1)**(j*(j+1)//2),1,(-1)**j) for j in range(4)]
    for H in bases:
        unit(H.det())
        for v in H:unit(sp.denom(v))
    alpha,beta = rho,-rho
    L,M = f-h*A**2/rho**2,2*(f+h*A**2/rho**2)
    target = sp.zeros(6,16)
    for j,(a,b,c) in enumerate([(3,0,1),(1,0,alpha),(1,3,beta),
                               (2,0,1/alpha),(2,3,1/beta),(2,1,alpha*beta)]):
        target[j,4*a+b]=1
        target[j,4*b+a]=-c
    target[5,15]=-L
    target[5,3]=-M
    target[5,0]=-L
    columns=[12,4,7,8,11,9]
    assert target[:,columns] == sp.eye(6)
    for j in range(4):
        moved = R*sp.kronecker_product(bases[j],bases[(j+1)%4]).T
        change = moved[:,columns].applyfunc(sp.cancel)
        assert (moved-change*target).applyfunc(sp.cancel) == sp.zeros(6,16),j
        unit(change.det())
    return {'status':'PASS','coefficient_field':'Q(rho,A,f,h)',
            'localization':'rho*A != 0',
            'all_four_edges_equal_with_unit_row_changes':True,
            'periodic_basis_change_period':4,'source_to_public_order':permutation,
            'alpha':str(alpha),'beta':str(beta),
            'C0':str(L),'C1':str(M),'C2':str(L),
            'scope':'Exact indexed relation isomorphism over the entire localization, including zero square coefficients. No all-degree AS or source-closure theorem inferred from finite calculation.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())),indent=2))
