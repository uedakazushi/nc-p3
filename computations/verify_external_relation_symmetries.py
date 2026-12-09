#!/usr/bin/env python3
"""Exact two-step normalizer symmetry for externally supplied relation rows.

Supply six 16-entry `relations` over Q(i,sqrt(2)). The optional four-entry
`two_step_diagonal` defaults to [1,I,-1,-1]. The operator is its tensor
fourth power followed by rotation by two positions. No private source
rows are stored. All-degree AS is an input, not a finite-test conclusion.
"""
import argparse
import json
from itertools import product
from pathlib import Path
import sympy as sp
from verify_external_relation_deformations import K,mat,mk,null,piv,sub,cols,flat,words,ix
from verify_external_relation_families import top_equations,orbit_matrix


def certificate(data):
    rows=data['relations']
    assert len(rows)==6 and all(len(row)==16 for row in rows)
    assert all(not sp.sympify(v).has(sp.Float) for row in rows for v in row)
    R=mat(rows);ann=null(R);assert ann.shape==(16,10)
    W=null(top_equations(ann.to_Matrix()));assert W.shape==(256,1)
    w=[row[0] for row in W.to_list()]
    linear=[]
    for order in [(0,1,2,3),(1,2,3,0)]:
        M=flat(w,order);assert len(piv(M))==6
        U=null(M.transpose()).transpose().to_list();V=null(M).to_list()
        linear.extend([[U[a][4*q[order[0]]+q[order[1]]]*V[4*q[order[2]]+q[order[3]]][b]
                        for q in words] for a,b in product(range(10),repeat=2)])
    L=mk(linear);T=null(L);O=orbit_matrix(W);O=cols(O,piv(O))
    assert (L*O).is_zero_matrix
    g=[K.from_sympy(sp.sympify(v)) for v in data.get('two_step_diagonal',['1','I','-1','-1'])]
    assert len(g)==4 and all(g)
    factors=[g[q[0]]*g[q[1]]*g[q[2]]*g[q[3]] for q in words]
    def sigma(A):
        a=A.to_list()
        return mk([[factors[i]*v for v in a[ix[q[2:]+q[:2]]]] for i,q in enumerate(words)])
    assert (sigma(W)-W).is_zero_matrix
    # Check the order on the entire ambient representation, not just the tangent.
    assert all(c**4==K.one for c in factors)
    difference=sigma(T)-T
    assert (L*difference).is_zero_matrix
    assert len(piv(O.hstack(difference)))==O.shape[1]
    def project(A):return (A+sigma(A)+sigma(sigma(A))+sigma(sigma(sigma(A)))).scalarmul(K.one/4)
    identity=mk([[K.one if i==j else K.zero for j in range(256)]for i in range(256)])
    fixed=project(identity);fixed=cols(fixed,piv(fixed))
    assert (sigma(fixed)-fixed).is_zero_matrix
    split=data.get('split_index',1)
    even=[4*a+b for a,b in product(range(4),repeat=2) if ((a==split)+(b==split))%2==0]
    odd=[i for i in range(16) if i not in even]
    ds=[g[a]*g[b] for a,b in product(range(4),repeat=2)]
    assert all(ds[j]**2==K.one for j in even)
    assert all(ds[j]**2==-K.one for j in odd)
    # The two-step equation is M=D M^t D in either adjacent cut.
    # Verify every coefficient of this equation on a basis of the fixed space.
    fl=fixed.to_list()
    for q in words:
        a=ix[q];b=ix[q[2:]+q[:2]]
        assert all(fl[a][j]==factors[a]*fl[b][j] for j in range(fixed.shape[1]))
    ranks=[]
    for order in [(0,1,2,3),(1,2,3,0)]:
        M=flat(w,order)
        ranks.append([len(piv(sub(M,even,even))),len(piv(sub(M,odd,odd)))])
    return {'coefficient_field':'Q(i,sqrt(2))','ambient_fixed_dimension':fixed.shape[1],
            'tangent_dimension':T.shape[1],'affine_orbit_dimension':O.shape[1],
            'normal_dimension':T.shape[1]-O.shape[1],'normal_action':'identity',
            'fixed_tangent_dimension':len(piv(project(T))),
            'fixed_orbit_dimension':len(piv(project(O))),
            'adjacent_even_odd_block_ranks':ranks,
            'even_block':'10x10 symmetric after diagonal row scaling',
            'odd_block':'6x6 alternating after diagonal row scaling'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args();result=certificate(json.loads(Path(args.input).read_text()))
    print(json.dumps({'status':'PASS',**result},indent=2))
