#!/usr/bin/env python3
"""Compare externally supplied Ore-carrier rows with the public completed face.

Five parameters are ell,v,eta,f,h in that order. The source parameter d
must already have been replaced by -1/(ell^3*v*eta^4), a surjective fourth-
root cover of the nonzero d-domain. Six source rows use order x,w,q,p.
No source relation table is stored. The exact comparison covers f=h=0.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp


def certificate(data):
    assert len(data['parameters']) == 5
    ell,v,eta,f,h = pars = tuple(sp.Symbol(x) for x in data['parameters'])
    assert len(set(pars)) == 5
    names = {str(x):x for x in pars}
    def parse(value):
        z = sp.cancel(sp.sympify(value,locals=names))
        assert not z.has(sp.Float) and z.free_symbols <= set(pars)
        return z
    R = sp.Matrix([[parse(z) for z in row] for row in data['relations']])
    assert R.shape == (6,16)
    def unit(z):
        for part in sp.fraction(sp.cancel(z)):
            poly = sp.Poly(part,*pars,domain=sp.QQ)
            assert not poly.is_zero
            for x in (ell,v,eta):
                divisor = sp.Poly(x,*pars,domain=sp.QQ)
                while poly.degree(x)>0 and poly.rem(divisor).is_zero:
                    poly = poly.exquo(divisor)
            assert poly.total_degree()==0
    for z in R:unit(sp.denom(z))
    perm = [3,1,0,2]
    H = [1,ell*eta,-1,1/(ell*eta)]
    moved = sp.zeros(6,16)
    for a,b in product(range(4),repeat=2):
        moved[:,4*perm[a]+perm[b]] = R[:,4*a+b]/H[b]
    alpha,beta = -1/(ell*v*eta),1/eta
    C0,C2 = ell*eta*f,-ell*eta*h
    target = sp.zeros(6,16)
    # Order u,x,y,t. These are the existing public completed Ore relations.
    for j,(a,b,c) in enumerate([(3,0,1),(1,0,alpha),(1,3,beta),
                               (2,0,1/alpha),(2,3,1/beta),(2,1,alpha*beta)]):
        target[j,4*a+b] = 1
        target[j,4*b+a] = -c
    target[5,15] = -C0
    target[5,0] = -C2
    columns = [12,4,7,8,11,9]
    assert target[:,columns] == sp.eye(6)
    change = moved[:,columns].applyfunc(sp.cancel)
    assert (moved-change*target).applyfunc(sp.cancel) == sp.zeros(6,16)
    unit(change.det())
    return {'status':'PASS','field':'Q(ell,v,eta,f,h)',
            'localization':'ell*v*eta != 0','all_six_rows_equal_with_invertible_row_change':True,
            'source_to_public_order':perm,'twist_diagonal':list(map(str,H)),
            'alpha':str(alpha),'beta':str(beta),'C0':str(C0),'C1':'0','C2':str(C2),
            'scope':'Exact full-domain relation identity; source AS and target whole-component theorem are separate inputs.'}


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())),indent=2))
