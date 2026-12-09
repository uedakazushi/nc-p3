#!/usr/bin/env python3
"""First-order quartic-center lifting at an externally supplied tensor.

Input: prime and 256 integer tensor coefficients. This certificate expects
adjacent ranks six and center dimension five at the supplied modular point.
It computes the tangent and orbit dimensions and retains every transverse direction,
checks full first-order path-flatness in degrees 1--5, and projects the
center derivative from its kernel to its cokernel. Orbit directions lift
by covariance. No private coefficients are stored or printed.

This is a finite-field calculation. In particular a zero obstruction does
not assert vanishing in characteristic zero or to higher orders.
"""
import argparse
from functools import cache
import itertools
import json
from pathlib import Path
import numpy as np
import sympy as sp
from flint import nmod_mat


def certificate(inp):
    p=inp['prime'];assert sp.isprime(p) and 3<p<1000000;assert len(inp['tensor'])==256 and all(isinstance(z,int)for z in inp['tensor']);words=list(itertools.product(range(4),repeat=4));ix={w:j for j,w in enumerate(words)};w=np.array([z%p for z in inp['tensor']],dtype=np.int64).reshape((4,)*4)
    def fl(a):return nmod_mat(np.array(a,dtype=np.int64).tolist(),p)
    def ar(a):return np.array([[int(a[j,k])for k in range(a.ncols())]for j in range(a.nrows())],dtype=np.int64)
    def rr(a):
     T,r=fl(a).rref();A=ar(T);piv=[int(np.flatnonzero(A[j])[0])for j in range(r)];return A[:r],piv
    L=[]
    for order in [(0,1,2,3),(1,2,3,0)]:
     M=fl(w.transpose(order).reshape(16,16));U,nu=M.transpose().nullspace();V,nv=M.nullspace();assert nu==nv==10
     for j,k in itertools.product(range(10),repeat=2):L.append([int(U[4*q[order[0]]+q[order[1]],j]*V[4*q[order[2]]+q[order[3]],k])for q in words])
    N,n=fl(L).nullspace();tangent_dimension=n;N=ar(N)[:,:n]
    O=np.array([[int(w[q[:slot]+(b,)+q[slot+1:]])if q[slot]==a else 0 for slot,a,b in itertools.product(range(4),repeat=3)]for q in words],dtype=np.int64)
    _,op=rr(O);O=O[:,op];orbit_dimension=len(op)
    _,piv=rr(np.concatenate((O,N),axis=1));choose=[j-orbit_dimension for j in piv if j>=orbit_dimension]
    n=len(choose);assert n==tangent_dimension-orbit_dimension and n>0
    D=N[:,choose].T.reshape((n,)+(4,)*4)
    assert not np.any(np.array(L,dtype=np.int64)@O%p)
    # Normalize with a fixed invertible minor and differentiate the full
    # row-space equations; the residual checks every unselected row too.
    def normalized(F,dF,expected=None):
     R,piv=rr(F);r=len(piv)
     if expected is not None:assert r==expected
     _,rows=rr(F.T);assert len(rows)==r
     A=F[np.ix_(rows,piv)];Ai=ar(fl(A).inv());R=Ai@F[rows]%p
     dA=dF[:,rows][:,:,piv];dR=(Ai@dF[:,rows]-((Ai@dA)%p)@R)%p
     residual=(dF-((dF[:,:,piv]@R)%p)-(F[:,piv]@dR)%p)%p
     assert not np.any(residual),('nonflat',F.shape,fl(residual.reshape(n,-1)).rank())
     return R,dR,piv
    relations=[];drelations=[]
    for pos in range(4):
     order=tuple((pos+j)%4 for j in range(4));F=w.transpose(order).reshape(16,16).T;dF=D.transpose((0,)+tuple(j+1 for j in order)).reshape(n,16,16).transpose(0,2,1)
     R,dR,piv=normalized(F,dF,6);relations.append(R.reshape(6,4,4));drelations.append(dR.reshape(n,6,4,4))
    basis={(pos,0):[()]for pos in range(4)};prefix={};dprefix={}
    @cache
    def image(pos,word):
     if not word:return np.ones(1,dtype=np.int64),np.zeros((n,1),dtype=np.int64)
     A=prefix[pos,len(word),word[0]];dA=dprefix[pos,len(word),word[0]];v,dv=image((pos+1)%4,word[1:]);return A@v%p,(dA@v+dv@A.T)%p
    for degree in range(1,6):
     for pos in range(4):
      nxt=(pos+1)%4;tails=basis[nxt,degree-1];width=len(tails);W=[(a,)+q for a in range(4)for q in tails];F=[];dF=[]
      if degree>=2:
       for r in range(6):
        for tail in basis[(pos+2)%4,degree-2]:
         row=[];drow=[]
         for a in range(4):
          v=np.zeros(width,dtype=np.int64);dv=np.zeros((n,width),dtype=np.int64)
          for b in range(4):
           x,dx=image(nxt,(b,)+tail);c=relations[pos][r,a,b];dc=drelations[pos][:,r,a,b];v+=c*x;dv+=c*dx+dc[:,None]*x[None,:]
          row.append(v%p);drow.append(dv%p)
         F.append(np.concatenate(row));dF.append(np.concatenate(drow,axis=1))
       R,dR,piv=normalized(np.array(F),np.array(dF).transpose(1,0,2))
      else:R=np.zeros((0,len(W)),dtype=np.int64);dR=np.zeros((n,0,len(W)),dtype=np.int64);piv=[]
      free=[j for j in range(len(W))if j not in piv];assert len(free)==[1,4,10,20,35,56][degree]
      P=np.zeros((len(free),len(W)),dtype=np.int64);dP=np.zeros((n,len(free),len(W)),dtype=np.int64);P[:,free]=np.eye(len(free),dtype=np.int64)
      P[:,piv]=-R[:,free].T%p;dP[:,:,piv]=-dR[:,:,free].transpose(0,2,1)%p
      basis[pos,degree]=[W[j]for j in free]
      for a in range(4):prefix[pos,degree,a]=P[:,a*width:(a+1)*width];dprefix[pos,degree,a]=dP[:,:,a*width:(a+1)*width]

    M=np.zeros((896,140),dtype=np.int64);dM=np.zeros((n,896,140),dtype=np.int64)
    for pos,a in itertools.product(range(4),repeat=2):
     nxt=(pos+1)%4;row=56*(4*pos+a)
     for j,q in enumerate(basis[pos,4]):
      v,dv=image(pos,q+(a,));M[row:row+56,35*pos+j]+=v;dM[:,row:row+56,35*pos+j]+=dv
     for j,q in enumerate(basis[nxt,4]):
      v,dv=image(pos,(a,)+q);M[row:row+56,35*nxt+j]-=v;dM[:,row:row+56,35*nxt+j]-=dv
    M%=p;dM%=p;R,piv=rr(M);assert len(piv)==135
    N,k=fl(M).nullspace();N=ar(N)[:,:k];assert k==5
    # Cokernel projection using a row-normalized basis avoids 761-by896 multiplication.
    _,rows=rr(M.T);A=M[np.ix_(rows,piv)];Ai=ar(fl(A).inv());E=dM@N%p
    obstruction=(E-(M[:,piv]@((Ai@E[:,rows])%p))%p)%p
    rank=fl(obstruction.reshape(n,-1)).rank()
    return {'prime':p,'ambient_tangent_dimension_mod_prime':tangent_dimension,'orbit_dimension_mod_prime':orbit_dimension,'transverse_dimension_mod_prime':n,'center_dimension_mod_prime':5,'center_lifting_obstruction_rank_mod_prime':rank,'five_center_tangent_dimension_mod_prime':tangent_dimension-rank,'degree_one_through_five_flat_first_order':True,'scope':'Modular first-order calculation only. Zero obstruction does not prove characteristic-zero vanishing, higher-order lifting, component membership, or all-degree AS regularity.'}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
