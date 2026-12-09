#!/usr/bin/env python3
"""Independent cyclic-square Ore anchor and finite-window certificate.

The displayed public algebra is defined in the manuscript. Its all-degree
AS property is proved by Ore extension. These exact calculations certify
its cyclic contraction and the smooth75-dimensional target component.
"""
from itertools import product
import json
import sympy as sp
from verify_external_relation_deformations import K,mat,null,words,ix
from verify_external_relation_families import top_equations
from verify_external_finite_window import certificate


def check(sign):
    phase=sign*sp.I
    # Verify all three skew-derivation identities in the quantum PBW basis.
    factors={(1,0):phase,(2,0):-phase,(2,1):phase}
    def reduce(word):
        word=list(word);factor=sp.S.One
        for k in range(len(word)):
            for j in range(len(word)-1):
                if word[j]>word[j+1]:
                    factor*=factors[word[j],word[j+1]]
                    word[j],word[j+1]=word[j+1],word[j]
        return tuple(word),sp.simplify(factor)
    for a in range(3):
        b=(a+1)%3;da=(a+1)%3;db=(b+1)%3;normal={}
        for word,c in [((da,da,b),1),((a,db,db),phase),
                       ((db,db,a),phase),((b,da,da),phase**2)]:
            q,f=reduce(word);normal[q]=normal.get(q,0)+c*f
        assert all(sp.simplify(v)==0 for v in normal.values())
    rows=[]
    for a,b in [(1,2),(2,0),(0,1)]:
        r=[0]*16;r[4*a+b]=1;r[4*b+a]=phase;rows.append(r)
    for a in range(3):
        r=[0]*16;r[12+a]=1;r[4*a+3]=-phase;r[5*((a+1)%3)]=-1;rows.append(r)
    ann=null(mat(rows));W=null(top_equations(ann.to_Matrix()));assert W.shape==(256,1)
    w=[v[0]for v in W.to_list()];first=next(v for v in w if v);w=[v/first for v in w]
    assert all(not v for q,v in zip(words,w)if q.count(3)>=2)
    g={q:w[ix[(3,)+q]]for q in product(range(3),repeat=3)}
    assert any(g.values()) and all(g[q]==g[q[1:]+q[:1]]for q in g)
    c=next(w[ix[q[1:]+q[:1]]]/v for q,v in zip(words,w)if v)
    assert all(w[ix[q[1:]+q[:1]]]==c*v for q,v in zip(words,w))
    assert c**2==-K.one
    # The kernel of the intrinsic cyclic-contraction test is nonzero exactly.
    imaginary=22
    def residue(v):
        e=sp.expand(K.to_sympy(v)).subs(sp.I,imaginary)
        e=sp.Rational(e);return int(e.p)*pow(int(e.q),-1,97)%97
    result=certificate({'prime':97,'tensor':[residue(v)for v in w]})
    assert result['affine_tangent_dimension_upper_bound']==76
    assert result['affine_orbit_dimension_lower_bound']==61
    assert result['opposite_rank_lower_bound']==12
    return {'sign':sign,'rotation_scalar':str(K.to_sympy(c)),
            'cyclic_contraction':'exact and nonzero','at_most_one_ore_letter':'exact',**result}


if __name__=='__main__':
    print(json.dumps({'status':'PASS','coefficient_field':'Q(i)','cases':[check(1),check(-1)]},indent=2))
