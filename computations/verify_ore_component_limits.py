#!/usr/bin/env python3
"""Universal inner-Ore contraction and cubic-potential component arguments.

No external coefficient table.  Quantum identities use the exact rational
function field in all ten parameters. Potential identities use Q in the full
cubic and symmetric-matrix coefficients. All-degree statements are proved
structurally in sections/ore_component_limits.tex.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
import json
import sympy as sp
from sympy.polys.fields import field


def quantum_contraction():
    K,e,m01,m02,m12,n0,n1,n2,c0,c1,c2 = field(
        'e,m01,m02,m12,n0,n1,n2,c0,c1,c2',sp.QQ)
    ns,cs=[n0,n1,n2],[c0,c1,c2]
    ms={(0,1):m01,(0,2):m02,(1,2):m12}
    rules={(j,i):{(i,j):1+e*v} for (i,j),v in ms.items()}
    q={(i,i):K.one for i in range(3)}
    for (i,j),v in ms.items():q[j,i]=1+e*v;q[i,j]=1/q[j,i]
    for i in range(3):
        rules[3,i]={(i,3):1+e*ns[i]}
        for j in range(3):rules[3,i][i,j]=cs[j]*(q[j,i]-1-e*ns[i])/e
    def clean(p):return {w:v for w,v in p.items() if v}
    @lru_cache(None)
    def normal(word):
        for pos in range(len(word)-1):
            pair=word[pos:pos+2]
            if pair in rules:
                out=defaultdict(lambda:K.zero)
                for replacement,v in rules[pair].items():
                    for nw,w in normal(word[:pos]+replacement+word[pos+2:]).items():out[nw]+=v*w
                return clean(out)
        return {word:K.one}
    def reduce(p):
        out=defaultdict(lambda:K.zero)
        for word,v in p.items():
            for nw,w in normal(word).items():out[nw]+=v*w
        return clean(out)
    for i,j,k in combinations(range(4),3):
        left={pair+(i,):v for pair,v in rules[k,j].items()}
        right={(k,)+pair:v for pair,v in rules[j,i].items()}
        assert reduce(left)==reduce(right)
    ee=sp.Symbol('e')
    for replacements in rules.values():
        for v in replacements.values():
            den=sp.denom(v.as_expr())
            assert sp.expand(den.subs(ee,0))!=0
            # In fact all denominators specialize to nonzero rational constants.
            assert den.subs(ee,0).is_number
    for i,j in product(range(3),repeat=2):
        signed=K.zero if i==j else (ms[i,j] if i<j else -ms[j,i])
        value=rules[3,i][i,j].as_expr().subs(ee,0)
        assert sp.expand(value-(cs[j]*(signed-ns[i])).as_expr())==0
    return {'four_PBW_ambiguities':'PASS','regular_at_e_zero':'all coefficients',
            'special_derivation':'x_i sum_j c_j(m_ji-n_i)x_j'}


def symmetric_tensor(polynomial,variables):
    out=defaultdict(lambda:sp.S.Zero)
    for powers,coefficient in sp.Poly(polynomial,*variables).terms():
        word=tuple(i for i,n in enumerate(powers) for _ in range(n))
        orbit=set(permutations(word))
        for w in orbit:out[w]+=coefficient/len(orbit)
    return dict(out)


def potential_identities():
    xyz=sp.symbols('x y z');x,y,z=xyz
    monomials=[x**i*y**j*z**(3-i-j) for i in range(4) for j in range(4-i)]
    coeffs=sp.symbols('f0:10')
    f=sum(a*b for a,b in zip(coeffs,monomials))
    relations=[]
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        row=defaultdict(lambda:sp.S.Zero,{(j,k):sp.S.One,(k,j):-sp.S.One})
        for word,v in symmetric_tensor(sp.diff(f,xyz[i]),xyz).items():row[word]-=v
        relations.append(dict(row))
    left=defaultdict(lambda:sp.S.Zero);right=defaultdict(lambda:sp.S.Zero)
    for i,r in enumerate(relations):
        for word,v in r.items():left[(i,)+word]+=v;right[word+(i,)]+=v
    assert all(sp.expand(left[w]-right[w])==0 for w in product(range(3),repeat=3))
    m=sp.Matrix(3,3,lambda i,j:sp.Symbol('m'+str(min(i,j))+str(max(i,j))))
    assert m==m.T
    bg=sp.zeros(3)
    for i,j in product(range(3),repeat=2):bg[j,i]+=m[i,j];bg[i,j]-=m[i,j]
    assert bg==sp.zeros(3)
    # Dominance of SL3 times the Hesse pencil: exact ten-dimensional Jacobian.
    f0=x**3+y**3+z**3
    directions=[3*xyz[i]**2*xyz[j] for i,j in product(range(3),repeat=2) if i!=j]
    directions += [3*x**3-3*z**3,3*y**3-3*z**3,f0,x*y*z]
    jac=sp.Matrix([[sp.Poly(v,*xyz).coeff_monomial(monomial) for v in directions]
                   for monomial in monomials])
    determinant=jac.det();assert determinant!=0
    return {'all_ten_cubic_coefficients_cyclic_identity':'PASS',
            'symmetric_PBW_matrix_identity':'PASS','Hesse_dominance_Jacobian_det':str(determinant)}


if __name__=='__main__':
    print(json.dumps({'quantum':quantum_contraction(),'potential':potential_identities(),
                      'status':'PASS'},indent=2))
