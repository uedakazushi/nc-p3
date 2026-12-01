#!/usr/bin/env python3
"""2026-12-02 / v1. Exact straight-line deformations at family(tau=1).

The tangent space is dimension 10.  Its exact affine-line directions are,
set-theoretically over a characteristic-zero field, two 3-planes and two lines.
Every such line retains a projective-line fiber on the opposite edge.
This is not a determination of the tangent cone or all nonlinear formal arcs.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from check_finite_edge_completion_moment import INDEX,SL3,companion_operator,commutator
from check_rank_z_one_boundary_family import family


def triples(vector):
    return tuple(tuple(sum((vector[24*side+8*j+i]*SL3[i]for i in range(8)),sp.zeros(3))for j in range(3))for side in range(3))


def tangent_basis():
    G,F,Q,P=family(1)
    A=companion_operator(F,Q)
    columns=[]
    for slot in range(3):
        for H in SL3:
            brackets=[commutator(H,p)for p in P]
            columns.append(sp.Matrix([brackets[d][a,c]if b==slot else 0 for a,b,c,d in INDEX]))
    J=A[:,:24].row_join(sp.Matrix.hstack(*columns)).row_join(A[:,24:])
    reduced,pivots=DomainMatrix.from_Matrix(J).to_field().rref()
    reduced=reduced.to_Matrix()
    free=tuple(j for j in range(72)if j not in pivots)
    assert free==(44,63,64,65,66,67,68,69,70,71)
    columns=[]
    for j in free:
        column=sp.eye(72)[:,j]
        for i,k in enumerate(pivots):column[k]=-reduced[i,j]
        columns.append(column)
    D=sp.Matrix.hstack(*columns)
    assert len(pivots)==62 and D.shape==(72,10) and J*D==sp.zeros(81,10)
    return (G,F,Q,P),J,D,free


def zero(M):return M.applyfunc(sp.expand)==sp.zeros(*M.shape)


def contains(gb,polynomial):
    assert sp.expand(gb.reduce(sp.expand(polynomial))[1])==0, polynomial


def main():
    point,J,D,free=tangent_basis();G,F,Q,P=point
    t=sp.symbols('t0:10');dG,dQ,dP=triples(D*sp.Matrix(t))
    quadratics=[sp.expand(commutator(dQ[b],dP[d])[a,c])for a,b,c,d in INDEX]
    polys=[sp.Poly(q,*t)for q in quadratics]
    monomials=sorted(set().union(*(set(q.monoms())for q in polys)),reverse=True)
    coefficients=sp.Matrix([[q.coeff_monomial(m)for m in monomials]for q in polys])
    assert len(DomainMatrix.from_Matrix(coefficients).to_field().rref()[1])==37
    assert len(DomainMatrix.from_Matrix(D[16:24,:]).to_field().rref()[1])==4
    gb=sp.groebner(quadratics,*t,order='grevlex')
    q,u,z=t[7],t[8],t[9]
    # First split: t3=0 at field-valued directions, then q=0 or q!=0.
    for p in (t[3]**2,
              q*(q+2*u-z)-3*t[3]*z,
              q*(t[0]-2*t[6]),
              q*(6*t[1]-q-2*u-5*z),
              q*(2*t[2]+q+2*u-z),
              q*(2*t[5]+q+4*u+z),
              t[0]*t[2]+2*q*(q-u-z)):
        contains(gb,p)
    # q!=0 gives component A by the hand elimination.  q=0 splits into
    # the two linear factors below; verify every reduced consequence used
    # in the finite case analysis, without claiming the original ideal radical.
    base=[p.subs({t[3]:0,q:0})for p in quadratics]
    base_gb=sp.groebner(base,t[0],t[1],t[2],t[4],t[5],t[6],u,z,order='grevlex')
    contains(base_gb,(t[5]+u+z)*(t[5]-u+2*z))
    variables=(t[0],t[1],t[2],t[4],t[6],u,z)
    L=sp.groebner([p.subs(t[5],-u-z)for p in base],*variables,order='grevlex')
    v=t[0]-2*t[6]
    for p in (t[2]**2,(2*u-z)**2,t[1]**2-z*z,z*(t[1]-z),v*t[4],v*t[6],v*z):
        contains(L,p)
    M=sp.groebner([p.subs(t[5],u-2*z)for p in base],*variables,order='grevlex')
    w=2*u-z
    for p in (v*(t[6]+3*z),t[4]*v,
              t[2]**2-sp.Rational(3,2)*v*z,
              w*w-sp.Rational(3,2)*v*z,
              t[0]*w,t[0]*(t[1]-z),z*(t[2]-w),
              z*(3*t[1]+w-3*z),t[0]*z+2*t[6]*(t[1]-2*z),
              v*z-6*t[1]**2-8*u*z+10*z*z):
        contains(M,p)
    print('PASS rank(J)=62, tangent dimension 10, G3 projection dimension 4; quadratic span dimension 37.')
    print('Canonical free G,Q,P coordinates:',free)
    print('PASS exact ideal memberships for the complete reduced straight-line branch analysis.')
    h,a,s=sp.symbols('h a s')
    components={
        'A':sp.Matrix([2*h,s,0,0,a,-s,h,s,0,s]),
        'B':sp.Matrix([2*h,s,0,0,a,-3*s/2,h,0,s/2,s]),
        'C':sp.Matrix([0,2*s,-3*s,0,0,-3*s,-3*s,0,-s,s]),
        'D':sp.Matrix([s,0,0,0,0,0,0,0,0,0]),
    }
    ell0=sp.Matrix([[1,-1,0]]);ell1=sp.Matrix([[1,0,-1]])
    for name,parameters in components.items():
        dg,dq,dp=triples(D*parameters)
        assert all(zero(commutator(x,y))for x in dq for y in dp)
        GG=tuple((G[i]+dg[i]).applyfunc(sp.expand)for i in range(3))
        QQ=tuple((Q[i]+dq[i]).applyfunc(sp.expand)for i in range(3))
        PP=tuple((P[i]+dp[i]).applyfunc(sp.expand)for i in range(3))
        assert all(sp.expand(commutator(GG[i],F[k])[j,l]+commutator(QQ[j],PP[l])[i,k])==0 for i,j,k,l in INDEX)
        zz=sp.Matrix([-2*s,0,1])if name=='A'else sp.Matrix([0,0,1])
        eigenvalue={'A':(1+2*h-4*s*s)/2,'B':(1+2*h)/2,'C':(1-6*s)/2,'D':(1+s)/2}[name]
        Fz=sum((zz[i]*GG[i].T for i in range(3)),sp.zeros(3))
        for ell in (ell0,ell1):
            assert zero(ell*Fz-eigenvalue*ell)
            Qell=sum((ell[i]*PP[i].T for i in range(3)),sp.zeros(3))
            out=Qell*zz
            assert all(sp.expand(out[i]*zz[j]-out[j]*zz[i])==0 for i in range(3)for j in range(i+1,3))
        print('PASS affine component',name,': full equations and opposite-edge projective-line fiber for all parameters.')
    print('This excludes straight-line entry into four-edge finiteness, not nonlinear deformations or all formal arcs.')


if __name__=='__main__':main()
