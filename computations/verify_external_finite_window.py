#!/usr/bin/env python3
"""Modular rank and finite-point certificate for an external four-tensor.

Input JSON: prime and tensor (256 integer residues, lexicographic order).
No private source coefficients are retained. A flat characteristic-zero
standard AS lift with rank-six cuts must be supplied separately. The
manuscript explains why the modular certificates then bound tangent/orbit
ranks and force a finite characteristic-zero point correspondence.
"""
import argparse
from itertools import product,combinations
import json
from pathlib import Path
from flint import nmod_mat
import sympy as sp


def linear_certificate(data):
    prime=data['prime'];assert sp.isprime(prime) and prime>3
    w=data['tensor'];assert len(w)==256 and all(isinstance(x,int)for x in w)
    words=list(product(range(4),repeat=4));ix={w:j for j,w in enumerate(words)}
    tangent=[];ranks=[]
    for order in [(0,1,2,3),(1,2,3,0),(0,2,1,3)]:
        M=nmod_mat(16,16,[w[ix[tuple(q[order.index(j)]for j in range(4))]]for q in words],prime)
        ranks.append(M.rank())
        if len(ranks)>2:break
        assert M.rank()==6
        U,nu=M.transpose().nullspace();V,nv=M.nullspace();assert nu==nv==10
        for j,k in product(range(10),repeat=2):
            tangent.append([int(U[4*q[order[0]]+q[order[1]],j]*V[4*q[order[2]]+q[order[3]],k])for q in words])
    O=nmod_mat([[w[ix[q[:slot]+(b,)+q[slot+1:]]]if q[slot]==a else 0
                 for slot,a,b in product(range(4),repeat=3)]for q in words],prime)
    L=nmod_mat(tangent,prime);assert L*O==nmod_mat(L.nrows(),O.ncols(),prime)
    return {'prime':prime,'adjacent_ranks':ranks[:2],'opposite_rank_lower_bound':ranks[2],
            'affine_tangent_dimension_upper_bound':256-L.rank(),
            'affine_orbit_dimension_lower_bound':O.rank()}


def certificate(data):
    linear=linear_certificate(data);prime=data['prime'];w=data['tensor']
    first=nmod_mat(16,16,w,prime);rref,rank=first.transpose().rref();assert rank==6
    rows=[[int(rref[j,k])for k in range(16)]for j in range(6)]
    x=sp.symbols('x0:4')
    A=sp.Matrix(6,4,lambda r,b:sum(rows[r][4*a+b]*x[a]for a in range(4)))
    minors=[sp.Poly(A[list(j),:].det(method='domain-ge'),*x,modulus=prime).as_expr()
            for j in combinations(range(6),4)]
    charts=[]
    for j in range(4):
        subs={x[q]:0 for q in range(j)};subs[x[j]]=1;variables=x[j+1:]
        values=[sp.expand(f.subs(subs))for f in minors]
        if not variables:
            charts.append({'leading_nonzero_coordinate':j,'empty':any(int(v)%prime for v in values),'dimension_at_most':0})
            continue
        G=sp.groebner(values,*variables,modulus=prime)
        empty=list(G)==[1];assert empty or G.is_zero_dimensional
        charts.append({'leading_nonzero_coordinate':j,'empty':empty,'dimension_at_most':0,
                       'groebner_degrees':[sp.Poly(f,*variables).total_degree()for f in G]})
    return {**linear,'finite_left_point_support':charts,
            'scope':'Upper bounds after the separately certified AS lift. Charts prove dimension zero, not reducedness or point-scheme length.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    parser.add_argument('--ranks-only',action='store_true',help='Do not inspect the point support; no finiteness conclusion.')
    args=parser.parse_args();data=json.loads(Path(args.input).read_text())
    result=linear_certificate(data) if args.ranks_only else certificate(data)
    if args.ranks_only:result['scope']='Linear ranks only; no point-support or all-degree AS conclusion.'
    print(json.dumps({'status':'PASS',**result},indent=2))
