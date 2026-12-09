#!/usr/bin/env python3
"""Exact stability and all-root normal-action certificate for external rows.

Input: six 16-entry relations over Q(i,sqrt(2)), optionally a four-entry
stabilizer_diagonal (the first alternating matrix). No private relation or
resulting tensor table is retained. The output certifies weight balance and
all eight normal actions. Closedness and local exhaustiveness use the
structural arguments in zero_witness_local_period.tex, not finite sampling.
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
    js=[j-O.shape[1] for j in piv(O.hstack(T)) if j>=O.shape[1]]
    S=cols(T,js);B=O.hstack(S)
    assert (T.shape[1],O.shape[1],S.shape[1])==(66,61,5)
    # Exact positive balance on the complete support, without a coefficient table.
    support=[q for q,c in zip(words,w) if c]
    M=sp.Matrix([[int(q[i]==a)-int(q[i]==3) for q in support]
                 for i in range(4) for a in range(3)])
    assert M.rank()==12
    one=sp.ones(len(support),1)
    balance=one-M.T*(M*M.T).inv()*M*one
    assert M*balance==sp.zeros(12,1) and all(x>0 for x in balance)
    u=[K.from_sympy(sp.sympify(x)) for x in data.get('stabilizer_diagonal',
          ['1','(1+I)/sqrt(2)','-I','I'])]
    assert len(u)==4 and len(set(u))==4 and all(x**8==K.one for x in u)
    v=[x**5 for x in u]
    assert len(set(v))==4
    factors=[u[q[0]]*v[q[1]]*u[q[2]]*v[q[3]] for q in words]
    def diagonal(A):return mk([[factors[i]*x for x in row] for i,row in enumerate(A.to_list())])
    def rotate(A):
        a=A.to_list();return mk([a[ix[q[1:]+q[:1]]] for q in words])
    first=next(i for i,c in enumerate(w) if c)
    ds=factors[first];rs=rotate(W).to_list()[first][0]/w[first]
    assert (diagonal(W).scalarmul(K.one/ds)-W).is_zero_matrix
    assert (rotate(W).scalarmul(K.one/rs)-W).is_zero_matrix
    pr=piv(B.transpose());inverse=sub(B,pr,range(66)).inv()
    def normal(A):
        c=inverse*sub(A,pr,range(5));assert (B*c-A).is_zero_matrix
        return sub(c,range(61,66),range(5))
    DN=normal(diagonal(S).scalarmul(K.one/ds))
    RN=normal(rotate(S).scalarmul(K.one/rs))
    I=mat(sp.eye(5).tolist())
    assert (DN**4-I).is_zero_matrix and (RN**4-I).is_zero_matrix
    assert (RN*DN-DN**5*RN).is_zero_matrix
    assert (RN**2-DN**2).is_zero_matrix
    roots=[RN*(DN**j)-I for j in range(8)]
    fixed=[5-len(piv(A)) for A in roots]
    assert fixed==[0,2,0,4,0,2,0,4]
    intersection=5-len(piv(roots[1].vstack(roots[3])))
    assert intersection==1
    # Characters are invariant under the lexicographic complement used above.
    ii=K.from_sympy(sp.I)
    characters=[]
    for a,b in product([K.one,ii,-K.one,-ii],repeat=2):
        dim=5-len(piv((DN-I.scalarmul(a)).vstack(RN-I.scalarmul(b))))
        if dim:characters.append({'D':str(K.to_sympy(a)),'rotation':str(K.to_sympy(b)),'multiplicity':dim})
    assert sum(x['multiplicity'] for x in characters)==5
    return {'coefficient_field':'Q(i,sqrt(2))','tangent_dimension':66,'orbit_dimension':61,
            'normal_dimension':5,'complete_support_size':len(support),
            'torus_weight_rank':12,'positive_balance_minimum':str(min(balance)),
            'all_root_fixed_dimensions':fixed,'two_maximal_fixed_spaces_intersection':intersection,
            'normal_characters':characters,
            'limits':'All-degree AS retained as input; closedness and full local period strata use the manuscript proof.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
