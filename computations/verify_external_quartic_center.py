#!/usr/bin/env python3
"""Quartic central-section bound for a supplied four-position tensor.

Input JSON has prime and 256 integer tensor entries in lexicographic order.
The construction uses all quadratic relations and all words through degree
five. It neither proves all-degree AS regularity nor lifts modular central
elements. For a separately certified flat AS lift, the modular kernel
dimension is an UPPER bound for its characteristic-zero quartic center.
With --graded-exact, the tensor entries are exact Q(i) expressions with
scalar cyclic rotation of order dividing four. Fourier decomposition of the four
positions gives four exact 224-by-35 skew-center systems. Their kernels
give the actual quartic center, not a modular bound. This mode also does
not certify all-degree AS regularity. No external table is retained.
"""
import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path
from flint import nmod_mat
from sympy.polys.matrices import DomainMatrix
import numpy as np
import sympy as sp


def graded_exact_certificate(data, return_model=False):
    field=sp.QQ_I
    tensor=[sp.sympify(v)for v in data['tensor']]
    assert len(tensor)==256
    assert all(not v.free_symbols and not v.has(sp.Float)for v in tensor)
    words=list(product(range(4),repeat=4));index={w:j for j,w in enumerate(words)}
    first=next(j for j,v in enumerate(tensor)if v)
    w=words[first];phase=sp.cancel(tensor[index[w[1:]+w[:1]]]/tensor[first])
    assert phase in (sp.S.One,sp.I,-sp.S.One,-sp.I)
    assert all(sp.expand(tensor[index[w[1:]+w[:1]]]-phase*v)==0
               for w,v in zip(words,tensor))
    def matrix(rows):
        return DomainMatrix(rows,(len(rows),len(rows[0])),field)
    cut=matrix([[field.from_sympy(v)for v in tensor[16*j:16*j+16]]for j in range(16)])
    table,pivots=cut.transpose().rref();assert len(pivots)==6
    relations=table.extract(range(6),range(16)).to_list()
    basis={0:[()]};prefix={};dimensions=[]
    @cache
    def image(word):
        if not word:return matrix([[field.one]])
        return prefix[len(word),word[0]]*image(word[1:])
    for degree in range(1,6):
        tails=basis[degree-1];width=len(tails)
        words=[(a,)+w for a in range(4)for w in tails];rows=[]
        if degree>=2:
            for relation in relations:
                for tail in basis[degree-2]:
                    row=[]
                    for a in range(4):
                        block=[field.zero]*width
                        for b in range(4):
                            coefficient=relation[4*a+b]
                            if coefficient:
                                for j,value in enumerate(image((b,)+tail).to_list()):
                                    block[j]+=coefficient*value[0]
                        row.extend(block)
                    rows.append(row)
        if rows:
            table,pivots=matrix(rows).rref();table=table.to_list()
        else:table=[];pivots=[]
        free=[j for j in range(len(words))if j not in pivots]
        assert len(free)==int(sp.binomial(degree+3,3))
        projection=[[field.zero]*len(words)for _ in free]
        for j,f in enumerate(free):projection[j][f]=field.one
        for row,p in enumerate(pivots):
            for j,f in enumerate(free):projection[j][p]=-table[row][f]
        projection=matrix(projection)
        basis[degree]=[words[f]for f in free];dimensions.append(len(free))
        for a in range(4):prefix[degree,a]=projection.extract(range(len(free)),range(a*width,(a+1)*width))
    right=[];left=[]
    for a in range(4):
        right.extend(matrix([[v[0]for v in image(w+(a,)).to_list()]for w in basis[4]]).transpose().to_list())
        left.extend(matrix([[v[0]for v in image((a,)+w).to_list()]for w in basis[4]]).transpose().to_list())
    right,left=matrix(right),matrix(left);assert right.shape==left.shape==(224,35)
    kernels=[];vectors=[]
    for scalar in (sp.S.One,sp.I,-sp.S.One,-sp.I):
        equations=right-left*field.from_sympy(scalar)
        kernel=equations.nullspace()
        assert (equations*kernel.transpose()).is_zero_matrix
        kernels.append({'scalar':str(scalar),'dimension':kernel.shape[0]})
        for row in kernel.to_Matrix().tolist():
            first=next(v for v in row if v)
            vectors.append((scalar,[sp.cancel(v/first)for v in row]))
    if return_model:
        # Internal exact data for further certificates; never print private rows.
        return relations,basis[4],vectors
    return {'coefficient_field':'Q(i)','rotation_scalar':str(phase),
            'path_dimensions_degrees_one_through_five':dimensions,
            'fourier_system_shape':[224,35],'skew_center_dimensions':kernels,
            'quartic_center_dimension_exact':sum(k['dimension']for k in kernels),
            'scope':'Exact degree-four center of the repeated graded window; no all-degree AS conclusion.'}


def certificate(data):
    prime=data['prime']
    assert sp.isprime(prime) and 3<prime<1000000
    tensor=data['tensor'];assert len(tensor)==256
    assert all(isinstance(v,int)for v in tensor)
    tensor=np.array([v%prime for v in tensor],dtype=np.int64).reshape((4,)*4)
    rules=[]
    for p in range(4):
        cut=tensor.transpose(tuple((p+j)%4 for j in range(4))).reshape(16,16)
        table,rank=nmod_mat(cut.T.tolist(),prime).rref();assert rank==6
        rules.append(np.array([[int(table[j,k])for k in range(16)]for j in range(6)],dtype=np.int64).reshape(6,4,4))
    basis={(p,0):[()]for p in range(4)};prefix={};dimensions=[]
    @cache
    def image(p,word):
        if not word:return np.ones(1,dtype=np.int64)
        return prefix[p,len(word),word[0]]@image((p+1)%4,word[1:])%prime
    for degree in range(1,6):
        dims=[]
        for p in range(4):
            following=(p+1)%4;tails=basis[following,degree-1];width=len(tails)
            words=[(a,)+word for a in range(4)for word in tails];rows=[]
            if degree>=2:
                for r in range(6):
                    for tail in basis[(p+2)%4,degree-2]:
                        rows.append(np.concatenate([sum((rules[p][r,a,b]*image(following,(b,)+tail)for b in range(4)),np.zeros(width,dtype=np.int64))for a in range(4)])%prime)
            if rows:
                table,rank=nmod_mat([row.tolist()for row in rows],prime).rref()
                pivots=[next(k for k in range(len(words))if table[j,k])for j in range(rank)]
            else:table=None;pivots=[]
            free=[k for k in range(len(words))if k not in pivots]
            assert len(free)==int(sp.binomial(degree+3,3))
            projection=np.zeros((len(free),len(words)),dtype=np.int64)
            projection[:,free]=np.eye(len(free),dtype=np.int64)
            for j,k in enumerate(pivots):projection[:,k]=[-int(table[j,f])%prime for f in free]
            basis[p,degree]=[words[k]for k in free]
            for a in range(4):prefix[p,degree,a]=projection[:,a*width:(a+1)*width]
            dims.append(len(free))
        dimensions.append(dims)
    equations=[]
    for p,a in product(range(4),repeat=2):
        following=(p+1)%4;block=np.zeros((56,140),dtype=np.int64)
        block[:,35*p:35*(p+1)]=np.stack([image(p,w+(a,))for w in basis[p,4]],axis=1)
        block[:,35*following:35*(following+1)]-=np.stack([image(p,(a,)+w)for w in basis[following,4]],axis=1)
        equations.extend((block%prime).tolist())
    rank=nmod_mat(equations,prime).rank()
    return {'prime':prime,'path_dimensions_degrees_one_through_five':dimensions,
            'central_equation_shape':[896,140],'central_equation_rank':rank,
            'quartic_center_dimension_mod_prime':140-rank,
            'characteristic_zero_interpretation':'upper bound only, assuming a separately certified flat AS lift'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    parser.add_argument('--graded-exact',action='store_true')
    args=parser.parse_args()
    check=graded_exact_certificate if args.graded_exact else certificate
    print(json.dumps({'status':'PASS',**check(json.loads(Path(args.input).read_text()))},indent=2))
