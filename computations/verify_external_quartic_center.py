#!/usr/bin/env python3
"""Quartic central-section bound for a supplied four-position tensor.

Input JSON has prime and 256 integer tensor entries in lexicographic order.
The construction uses all quadratic relations and all words through degree
five. It neither proves all-degree AS regularity nor lifts modular central
elements. For a separately certified flat AS lift, the modular kernel
dimension is an UPPER bound for its characteristic-zero quartic center.
No external coefficient table is retained.
"""
import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path
from flint import nmod_mat
import numpy as np
import sympy as sp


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
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
