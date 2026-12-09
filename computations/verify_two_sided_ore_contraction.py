#!/usr/bin/env python3
"""All coefficients of the two-sided matrix-Ore translation limit.

No external source table. Rational function field in all eight parameters;
four full degree-three ambiguities and all six generic basis-change
identities. The manuscript proves flatness and AS in every degree.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
import sympy as sp
from sympy.polys.fields import field


def check():
    K,e,a,b,k,l,F0,F1,F2 = field('e,a,b,k,l,F0,F1,F2',sp.QQ)
    r,s=1+e*a,1+e*b
    F={(0,0):F0,(0,1):F1,(1,1):F2}
    rules={(1,0):{(0,1):K.one},
           (2,0):{(0,2):r,(0,1):k*(1-r)/e},
           (2,1):{(1,2):s,(1,1):k*(1-s)/e},
           (3,0):{(0,3):1/r,(0,0):l*(1-1/r)/e},
           (3,1):{(1,3):1/s,(0,1):l*(1-1/s)/e},
           (3,2):{(2,3):r*s,(1,3):k*(1/s-r*s)/e,
                  (0,2):l*(1-r*r*s)/e,**F}}
    def reducer(rules):
        @lru_cache(None)
        def normal(word):
            for position in range(len(word)-1):
                pair=word[position:position+2]
                if pair in rules:
                    out=defaultdict(lambda:K.zero)
                    for replacement,value in rules[pair].items():
                        for nw,coefficient in normal(word[:position]+replacement+word[position+2:]).items():
                            out[nw]+=value*coefficient
                    return {w:c for w,c in out.items()if c}
            return {word:K.one}
        def reduce(polynomial):
            out=defaultdict(lambda:K.zero)
            for word,value in polynomial.items():
                for nw,coefficient in normal(word).items():out[nw]+=value*coefficient
            return {w:c for w,c in out.items()if c}
        return reduce
    reduce=reducer(rules)
    for i,j,h in combinations(range(4),3):
        assert reduce({pair+(i,):v for pair,v in rules[h,j].items()}) == reduce({(h,)+pair:v for pair,v in rules[j,i].items()})
    ee=sp.Symbol('e')
    for row in rules.values():
        for value in row.values():
            denominator=sp.denom(value.as_expr())
            assert denominator.subs(ee,0).is_number and denominator.subs(ee,0)!=0
    special={(2,0):{(0,2):1,(0,1):-k*a},(2,1):{(1,2):1,(1,1):-k*b},
             (3,0):{(0,3):1,(0,0):l*a},(3,1):{(1,3):1,(0,1):l*b},
             (3,2):{(2,3):1,(1,3):-k*(a+2*b),(0,2):-l*(2*a+b),**F}}
    for pair,row in special.items():
        for word,value in row.items():
            value=K(value)
            assert sp.cancel(rules[pair][word].as_expr().subs(ee,0)-value.as_expr())==0
    old={(1,0):{(0,1):K.one},(2,0):{(0,2):r},(2,1):{(1,2):s},
         (3,0):{(0,3):1/r},(3,1):{(1,3):1/s},
         (3,2):{(2,3):r*s,(0,0):F0,(0,1):F1-k*l*(r*r*s-1/s)/(e*e),(1,1):F2}}
    oldreduce=reducer(old)
    changes=[{(0,):K.one},{(1,):K.one},{(2,):K.one,(1,):k/e},{(3,):K.one,(0,):l/e}]
    def expand(word):
        out={():K.one}
        for letter in word:
            nxt=defaultdict(lambda:K.zero)
            for prefix,c in out.items():
                for suffix,d in changes[letter].items():nxt[prefix+suffix]+=c*d
            out=dict(nxt)
        return out
    for pair,row in rules.items():
        result=defaultdict(lambda:K.zero,expand(pair))
        for word,value in row.items():
            for nw,c in expand(word).items():result[nw]-=value*c
        assert oldreduce(result)=={}
    return {'result':'PASS','coefficient_field':'Q(e,a,b,k,l,F0,F1,F2)',
            'all_four_PBW_ambiguities':True,'all_six_generic_basis_changes':True,
            'all_coefficients_regular_at_e_zero':True,'full_parameter_limit':True}


if __name__=='__main__':print(json.dumps(check(),indent=2))
