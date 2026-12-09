#!/usr/bin/env python3
"""Flat unipotent contraction built from the public matrix-Ore family.

All identities are over Q[e,k,(1-e/2)^-1,(1+e/2)^-1].  The change of basis
to the diagonal Ore family additionally inverts e; its transformed relations
and the PBW certificate do not. No private source coefficient table is used.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import json
import sympy as sp

e, k = sp.symbols('e k')
h, j = 1-e/2, 1+e/2
lam = j/h
RULES = {
    (1,0): {(0,1):1},
    (2,1): {(1,2):lam,(0,0):e/h},
    (2,0): {(0,2):1,(1,2):k/h,(0,0):k/h},
    (3,0): {(0,3):1,(1,3):-k/j},
    (3,1): {(1,3):1/lam},
    (3,2): {(2,3):lam,(0,3):2*k/h,(1,3):-k*k/(h*j)},
}


def clean(p):
    out = {word:sp.cancel(value) for word,value in p.items()}
    return {word:value for word,value in out.items() if value != 0}


@lru_cache(None)
def normal(word):
    for n in range(len(word)-1):
        pair = word[n:n+2]
        if pair in RULES:
            out = defaultdict(lambda:sp.S.Zero)
            for replacement,v in RULES[pair].items():
                for new_word,w in normal(word[:n]+replacement+word[n+2:]).items():
                    out[new_word] += v*w
            return clean(out)
    return {word:sp.S.One}


def reduce(p):
    out = defaultdict(lambda:sp.S.Zero)
    for word,v in p.items():
        for new_word,w in normal(word).items():out[new_word] += v*w
    return clean(out)


def multiply(left,right):
    out = defaultdict(lambda:sp.S.Zero)
    for x,v in left.items():
        for y,w in right.items():out[x+y] += v*w
    return reduce(out)


def linear_combination(*terms):
    out = defaultdict(lambda:sp.S.Zero)
    for scalar,p in terms:
        for word,v in p.items():out[word] += scalar*v
    return clean(out)


def verify():
    for triple in combinations(range(4),3):
        word=tuple(reversed(triple))
        left={pair+(word[2],):v for pair,v in RULES[word[:2]].items()}
        right={(word[0],)+pair:v for pair,v in RULES[word[1:]].items()}
        assert reduce(left)==reduce(right)
    sigma=sp.Matrix([[1,0],[k/h,lam]])
    tau=sp.Matrix([[1,0,2*k/h],[-k/j,1/lam,-k*k/(h*j)],[0,0,lam]])
    assert sp.cancel(sigma.det()-lam)==0 and sp.cancel(tau.det()-1)==0
    for replacements in RULES.values():
        for value in replacements.values():
            denominator=sp.factor(sp.denom(sp.cancel(value)))
            assert all(sp.degree(f,e)==0 or f in (e-2,e+2) or
                       sp.cancel(f/(e-2)).is_number or sp.cancel(f/(e+2)).is_number
                       for f,m in sp.factor_list(denominator)[1])
    # Undo the conic shear: B=b-k/e*c, C=c, D=d+2*k/e*b-k^2/e^2*c.
    b,c,d,x=({(n,):sp.S.One} for n in range(4))
    b0=linear_combination((1,b),(-k/e,c))
    d0=linear_combination((1,d),(2*k/e,b),(-k*k/e**2,c))
    def zero(*terms):assert linear_combination(*terms)=={}
    zero((1,multiply(b0,c)),(-1,multiply(c,b0)))
    zero((1,multiply(d0,b0)),(-1,multiply(b0,d0)))
    zero((1,multiply(d0,c)),(-lam,multiply(c,d0)),(-(lam-1),multiply(b0,b0)))
    zero((1,multiply(x,b0)),(-1,multiply(b0,x)))
    zero((1,multiply(x,c)),(-1/lam,multiply(c,x)))
    zero((1,multiply(x,d0)),(-lam,multiply(d0,x)))
    # These six are exactly A_{diag(lam,1),(lam-1)b0^2}, base (x,b0).
    z=sp.symbols('z',nonzero=True)
    scales=[1,z,1/z,1]
    for (i,n), replacements in RULES.items():
        for (p,q),value in replacements.items():
            assert sp.cancel(value*scales[i]*scales[n]/(scales[p]*scales[q])-
                             sp.sympify(value).subs(k,k/z))==0
    # Thus all nonzero k at e=0 give one graded, hence indexed, class.
    assert all(sp.cancel(v).subs({e:0,k:0}) == int(replacement==tuple(reversed(pair)))
               for pair,replacements in RULES.items() for replacement,v in replacements.items())
    return {'all_four_PBW_overlaps':'PASS','Ore_automorphism_determinants':[str(lam),'1'],
            'six_diagonal_Ore_relation_comparisons':'PASS','nonzero_k_normalization':'PASS',
            'coefficient_domain':'Q[e,k,1/(e-2),1/(e+2)]','status':'PASS'}


if __name__=='__main__':print(json.dumps(verify(),indent=2))
