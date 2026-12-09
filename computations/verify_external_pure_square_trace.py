#!/usr/bin/env python3
"""Compare an external CY tensor to the public pure-square trace family.

JSON: tensor, symbols, unit_polynomials, twist_diagonal, letter_permutation.
Checks a top-preserving diagonal automorphism, its ordinary right twist,
all256 target coefficients and both public parameter equations. All input
and normalization denominators must be units on the stated full domain.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_central_pbw_support_zero_pure_square_family import word_classes


def check(data):
    symbols=tuple(sp.Symbol(name)for name in data['symbols'])
    assert symbols
    names={str(x):x for x in symbols}|{'I':sp.I}
    def parse(value):
        value=sp.cancel(sp.sympify(value,locals=names))
        assert not value.has(sp.Float)and value.free_symbols<=set(symbols)
        return value
    units=[sp.Poly(parse(value),*symbols,domain=sp.QQ_I)for value in data['unit_polynomials']]
    assert all(not p.is_zero for p in units)
    def polynomial_unit(value):
        p=sp.Poly(value,*symbols,domain=sp.QQ_I)
        if p.is_zero:return False
        for u in units:
            while True:
                g=p.gcd(u)
                if not g.total_degree():break
                p=p.exquo(g)
        return not p.total_degree()
    def unit(value):
        n,d=sp.fraction(sp.cancel(value));return polynomial_unit(n)and polynomial_unit(d)
    w=list(map(parse,data['tensor']));H=list(map(parse,data['twist_diagonal']))
    assert len(w)==256 and len(H)==4 and all(unit(v)for v in H)
    assert all(polynomial_unit(sp.fraction(v)[1])for v in w+H)
    words=list(product(range(4),repeat=4));ix={q:j for j,q in enumerate(words)}
    assert all(sp.cancel(w[j]+w[ix[q[1:]+q[:1]]])==0 for j,q in enumerate(words))
    multipliers={sp.cancel(sp.prod(H[i]for i in q))for q,v in zip(words,w)if v}
    assert len(multipliers)==1
    permutation=data['letter_permutation'];assert sorted(permutation)==list(range(4))
    moved={tuple(permutation[j]for j in q):sp.cancel(v/sp.prod(H[j]**n for n,j in enumerate(q)))for q,v in zip(words,w)}
    scale=moved[0,1,2,3];assert unit(scale)
    moved={q:sp.cancel(v/scale)for q,v in moved.items()}
    h=[moved[j,j,j,3-j]for j in range(4)]
    p,q=moved[0,1,3,2],moved[0,2,3,1]
    assert unit(p+q)
    E=sp.cancel(2/(p+q));T=sp.prod(h)
    assert sp.cancel(p*q+T*E*E-1-T)==0
    classes=word_classes()
    for word,value in moved.items():
        kind=classes.get(word)
        if kind is None:expected=0
        elif kind==0:expected=h[next(j for j in range(4)if word.count(j)==3)]
        elif kind in(1,2):
            a,b=sorted(set(word));expected=h[a]*h[b]*(E if kind==2 else 1)
        else:expected={3:1,4:p,5:q}[kind]
        assert sp.cancel(value-expected)==0
    return {'result':'PASS','full_domain_units':data['unit_polynomials'],
            'twist_top_character':str(next(iter(multipliers))),
            'normalizing_coefficient':str(scale),'H':list(map(str,h)),
            'E':str(E),'p':str(p),'q':str(q),'T':str(T),
            'all_256_coefficients_and_parameter_equations':True}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('input',type=Path)
    args=parser.parse_args();print(json.dumps(check(json.loads(args.input.read_text())),indent=2))
