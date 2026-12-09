#!/usr/bin/env python3
"""A reduced four-cycle frame and rank-one neutral fiber for an external I point.

Input is an authorized exact256-coefficient Q(i) tensor. No private coefficient
rows or point coordinates are output. Modular units support the separate
characteristic-zero etale-lifting proof; no new all-degree AS test is made.
"""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp
from flint import nmod_mat
from verify_negative_two_base import NEUTRAL, frame_blocks, neutral_base


def certificate(data, p, i):
    assert sp.isprime(p) and 3<p<1000 and (i*i+1)%p==0
    def residue(value):
        value = sp.expand(sp.sympify(value))
        assert not value.free_symbols and not value.has(sp.Float)
        re,im = value.as_real_imag()
        return (int(re.p)*pow(int(re.q),-1,p)+i*int(im.p)*pow(int(im.q),-1,p))%p
    w = [residue(v) for v in data['tensor']]
    assert len(w)==256
    cut = nmod_mat(16,16,w,p)
    tab,rank = cut.transpose().rref()
    assert rank==6
    R = sp.Matrix([[int(tab[a,b]) for b in range(16)] for a in range(6)])
    x = sp.symbols('x:4')
    M = sp.Matrix(6,4,lambda a,b:sum(R[a,4*j+b]*x[j] for j in range(4)))
    equations = [sp.Poly(M.extract(rows,range(4)).det(method='domain-ge'),*x,modulus=p).as_expr()
                 for rows in combinations(range(6),4)]
    G = list(sp.groebner([f.subs(x[0],1) for f in equations],*x[1:],modulus=p))
    assert len(G)==3 and sp.diff(G[0],x[1])==1 and sp.diff(G[1],x[2])==1
    assert (G[0]-x[1]).free_symbols <= {x[3]} and (G[1]-x[2]).free_symbols <= {x[3]}
    assert G[2].free_symbols <= {x[3]}
    points = []
    for value in range(1,p):
        if int(G[2].subs(x[3],value))%p:
            continue
        point = [1,int((x[1]-G[0]).subs(x[3],value))%p,
                   int((x[2]-G[1]).subs(x[3],value))%p,value]
        assert all(int(f.subs(dict(zip(x,point))))%p==0 for f in G)
        points.append(point)
    assert points
    def shift(point):
        evaluation = nmod_mat([[sum(int(R[a,4*j+b])*point[j] for j in range(4))%p
                               for b in range(4)] for a in range(6)],p)
        K,n = evaluation.nullspace()
        assert n==1
        values = [int(K[j,0]) for j in range(4)]
        inverse = pow(next(v for v in values if v),-1,p)
        return [v*inverse%p for v in values]
    cycle = [points[0]]
    for _ in range(3):cycle.append(shift(cycle[-1]))
    assert shift(cycle[-1])==cycle[0] and len({tuple(v) for v in cycle})==4
    jacobian_ranks = []
    for a in range(4):
        xx,yy = cycle[a],cycle[(a+1)%4]
        assert xx[0]==yy[0]==1
        J = [[sum(int(R[r,4*j+b])*yy[b] for b in range(4))%p for j in range(1,4)]
             +[sum(int(R[r,4*b+j])*xx[b] for b in range(4))%p for j in range(1,4)]
             for r in range(6)]
        jacobian_ranks.append(nmod_mat(J,p).rank())
    assert jacobian_ranks==[6]*4
    even = np.array([cycle[j] for j in (0,2,1,3)],dtype=np.int64).T
    odd = np.array([cycle[j] for j in (1,3,2,0)],dtype=np.int64).T
    assert nmod_mat(even.tolist(),p).det() and nmod_mat(odd.tolist(),p).det()
    framed = np.einsum('ijkl,ia,jb,kc,ld->abcd',np.array(w,dtype=np.int64).reshape((4,)*4),
                       even,odd,even,odd,optimize=True)%p
    pi = (1,0,3,2)
    words = list(product(range(4),repeat=4))
    reps = [v for v in words if v<v[2:]+v[:2] and v[0]!=v[1] and v[2]!=v[3]
            and v[2]!=pi[v[1]] and v[0]!=pi[v[3]]]
    assert np.all((framed+framed.transpose(2,3,0,1))%p==0)
    assert all(framed[v]==0 for v in words if v[0]==v[1] or v[2]==v[3]
               or v[2]==pi[v[1]] or v[0]==pi[v[3]])
    zz = [int(framed[v]) for v in reps]
    assert len(zz)==38 and all(zz)
    delta = (zz[7]*zz[28]-zz[11]*zz[16])%p
    assert delta
    z = sp.symbols('z:38')
    B,D,C = frame_blocks(z)
    values = {z[j]:zz[j] for j in NEUTRAL}
    def matrix(A,substitutions):
        return nmod_mat([[int(v.subs(substitutions))%p for v in row] for row in A.tolist()],p)
    U = matrix(neutral_base(z),values)
    DD = matrix(D,values)
    def sub(A,rows,cols):
        return nmod_mat([[int(A[a,b]) for b in cols] for a in rows],p)
    pivot4,remaining5 = (1,2,5,6),(0,3,4,7,8)
    schur = sub(U,remaining5,remaining5)+sub(U,pivot4,remaining5).transpose()*sub(U,pivot4,pivot4).inv()*sub(U,pivot4,remaining5)
    assert all(schur[a,b] for a,b in combinations(range(5),2))
    # Canonical kernel bases on the common t04!=0 Pluecker chart.
    chosen = (0,1,2,5,6,8)
    remaining = (3,4,7)
    top = -sub(U,chosen,chosen).inv()*sub(U,chosen,remaining)
    KU = nmod_mat(9,3,[0]*27,p)
    for a in range(9):
        for b in range(3):KU[a,b]=int(a==remaining[b]) if a in remaining else top[chosen.index(a),b]
    dp = (0,5,6)
    dr = (1,2,3,4,7,8)
    top = -sub(DD,range(3),dp).inv()*sub(DD,range(3),dr)
    KD = nmod_mat(9,6,[0]*54,p)
    for a in range(9):
        for b in range(6):KD[a,b]=int(a==dr[b]) if a in dr else top[dp.index(a),b]
    assert U.rank()==6 and DD.rank()==3 and U*KU==nmod_mat(9,3,[0]*27,p) and DD*KD==nmod_mat(3,6,[0]*18,p)
    ys = [j for j in range(38) if j not in NEUTRAL]
    columns = []
    for j in ys:
        unit = {v:int(v==z[j]) for v in z}
        left = matrix(B,unit)*KU
        right = KD.transpose()*matrix(C,unit)*KD
        columns.append([int(left[a,b]) for a in range(3) for b in range(3)]
                       +[int(right[a,b]) for a,b in combinations(range(6),2)])
    L = nmod_mat(columns,p).transpose()
    assert L.rank()==18 and L*nmod_mat([[zz[j]] for j in ys],p)==nmod_mat(24,1,[0]*24,p)
    normalized_columns = [a for a,j in enumerate(ys) if j!=32]
    reduced,rank = sub(L,range(24),normalized_columns).transpose().rref()
    assert rank==18
    row_indices = [next(j for j in range(24) if reduced[a,j]) for a in range(18)]
    assert sub(L,row_indices,normalized_columns).det()
    return {
        'prime':p,'i_residue':i,'reduced_cycle_length':4,
        'point_graph_jacobian_ranks':jacobian_ranks,
        'both_point_frames_invertible':True,'nonzero_frame_coordinate_count':38,
        'grassmann_delta_nonzero':True,'neutral_base_rank':U.rank(),
        'linear_map_rank':18,'linear_kernel_dimension':1,
        'all_ten_pluecker_coordinates_nonzero':True,
        'normalized_coordinate_index':32,'normalized_kernel_row_indices':row_indices,
        'scope':'Finite-field unit certificates at reduced point pairs. Etale characteristic-zero lifting and known smooth I branch are separate proof inputs. No private coefficients output.',
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--prime',type=int,default=97)
    parser.add_argument('--i-residue',type=int,default=22)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(args.input.read_text()),args.prime,args.i_residue)},indent=2))
