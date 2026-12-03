#!/usr/bin/env python3
"""Uniform original R1/R2 and the low-degree D3 locus at cusp mother infinity.

2026-12-03 / v1.  Every elimination pivot is a nonzero rational constant.
Both original maximal minors are checked to equal 1, every reconstructed
kernel column is substituted into the entire original operator, and the
free coordinates form identity matrices.  No parameter is inverted.
"""
from __future__ import annotations

import sympy as sp
from cubic_cone_genus_two_cusp_attached_infinite import (
    model,relation_operator,Y,u,g12,v,j,jet)


def constant_pivot_kernel(operator):
    rows={i:{k:sp.expand(x) for k,x in enumerate(row) if x!=0}
          for i,row in enumerate(operator.tolist())}
    rows={i:row for i,row in rows.items() if row}
    pivots=[];pairs=[]
    while rows:
        choices=[((len(row)-1)*(sum(k in other for other in rows.values())-1),
                   len(row),i,k)
                 for i,row in rows.items() for k,x in row.items() if x.is_number]
        assert choices,'No constant pivot: a further argument would be required'
        _,_,i,k=min(choices);value=rows[i][k]
        pivot={h:sp.expand(x/value) for h,x in rows[i].items() if h!=k}
        for h in list(rows):
            if h==i or k not in rows[h]:continue
            scale=rows[h].pop(k)
            for column,x in pivot.items():
                expression=sp.expand(rows[h].get(column,0)-scale*x)
                if expression!=0:rows[h][column]=expression
                else:rows[h].pop(column,None)
            if not rows[h]:del rows[h]
        del rows[i]
        pivots.append((k,pivot,value));pairs.append((i,k))
    free=[k for k in range(operator.cols) if k not in [x[0] for x in pivots]]
    vectors=[]
    for k in free:
        vector={k:sp.Integer(1)}
        for column,pivot,_ in reversed(pivots):
            vector[column]=sp.expand(-sum(x*vector.get(h,0) for h,x in pivot.items()))
        vectors.append([vector.get(h,0) for h in range(operator.cols)])
    frame=sp.Matrix(vectors)
    assert (operator*frame.T).applyfunc(sp.expand).is_zero_matrix
    assert frame[:,free]==sp.eye(len(free))
    minor=operator.extract([x[0] for x in pairs],[x[1] for x in pairs]).det(method='domain-ge')
    assert minor==1
    return frame,dict(rank=len(pairs),minor=minor,pivot_pairs=pairs,free_columns=free)


def relations(verbose=False):
    data=model();matrices=[];certificates=[]
    for degree,shape,rank in ((1,(20,20),16),(2,(45,60),36)):
        operator,powers,denominator,_=relation_operator(data,degree)
        assert operator.shape==shape and denominator==1
        frame,certificate=constant_pivot_kernel(operator)
        assert certificate['rank']==rank
        monomials=[sp.prod(Y[i] for i in indices) for indices in powers]
        matrix=sp.Matrix(4,frame.rows,lambda i,k:sp.expand(sum(
            frame[k,i*len(monomials)+h]*monomial for h,monomial in enumerate(monomials))))
        matrices.append(matrix);certificates.append(certificate)
        if verbose:print('Original R'+str(degree),'uniform rank',rank,
                         'kernel',frame.rows,'unit minor 1 PASS',flush=True)
    return data,matrices[0],matrices[1],certificates


def verify_three_generator_support(L,N):
    a,b,c,d,e=Y
    lam=u**2+g12*v
    assert L[:,2]==sp.Matrix([-e*jet,0,b,-a-e*j])
    assert (L[:,3]-sp.Matrix([0,-e,d+e*lam,-c*g12+d*u])).applyfunc(sp.expand).is_zero_matrix
    T=L.row_join(N)
    schur=(T+L[:,3]*T[1,:]).subs(e,1).applyfunc(sp.expand)
    assert schur[0,2]==-jet and schur[2,2]==b and schur[3,2]==-a-j
    simple={jet:0,b:0,a:-j}
    assert sp.expand(schur[0,0].subs(simple)-c-u*(v-g12*j))==0
    assert sp.expand(schur[0,1].subs(simple)-d+g12**2*j+g12*v+2*u**2)==0
    point={a:-j,b:0,c:u*(g12*j-v),d:g12**2*j+g12*v+2*u**2,jet:0}
    P=(g12*j+v)**2+4*j*u**2
    values=schur.subs(point,simultaneous=True).applyfunc(sp.expand)
    assert sp.expand(values[2,0]-P)==0
    assert all(sp.rem(value,P,v)==0 for value in values)
    # At e=0 and (c,d)!=(0,0), rank-one of L forces a=b=d=0,
    # g12*c=0, hence c!=0,g12=0; columns 0,1 have minor -c^2.
    boundary=L.subs({e:0,a:0,b:0,d:0,g12:0},simultaneous=True)
    assert sp.expand(boundary.extract([0,2],[0,1]).det()+c**2)==0
    # At e=c=d=0, the only possible rank-one point is
    # g12=0, [a:b:c:d:e]=[-u:1:0:0:0]. A genuine quadratic excludes it.
    candidate={e:0,c:0,d:0,g12:0,a:-u,b:1}
    block=T.subs(candidate,simultaneous=True).extract([1,2],[2,14])
    assert block.det()==-1
    print('All-projective low-degree D3: singleton iff s=0 and P=0; otherwise empty PASS')


if __name__=='__main__':
    _,L,N,_=relations(verbose=True)
    verify_three_generator_support(L,N)
