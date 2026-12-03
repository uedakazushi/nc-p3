#!/usr/bin/env python3
"""All zero normal jets at cusp mother infinity: exact original certificate.

2026-12-03 / v1.  The complete original R1/R2 frames, all projective
boundaries, the cubic on the principal conic, and four uniform quartic
lower bounds are reconstructed.  No parameter divisor is inverted.
"""
from __future__ import annotations

import sympy as sp
from cubic_cone_genus_two_cusp_attached_infinite import (
    model,relation_operator,t,U,V,Y,u,g12,v,j,jet)
from verify_cubic_cone_genus_two_cusp_attached_infinite_relations import relations
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify_support():
    _,L,N,_=relations();a,b,c,d,e=Y;k=g12
    T=L.row_join(N).subs(jet,0)
    M=T.subs(e,1)
    R=(M+M[:,3]*M[1,:]).extract([0,2,3],range(28)).applyfunc(sp.expand)
    assert R[:,2]==sp.Matrix([0,b,-a-j])
    c0=u*(k*j-v);d0=k*k*j+k*v+2*u*u
    assert sp.expand(R[0,0]-c+c0)==0
    assert sp.expand(R[0,1]-d+d0)==0
    S=R.subs({c:c0,d:d0},simultaneous=True)
    assert sp.expand(S[0,4+23]+k*b)==0
    assert sp.expand(S[0,4+16]+k*(a+j))==0
    assert sp.expand(S[0,4+22]+a+b*u+j)==0

    B,E=sp.symbols('B E');W=v+k*j;P=sp.expand(W*W+4*j*u*u)
    plane=sp.Matrix([[B,E],[P*e+j*E,-B],
        [-W*B+2*j*u*E+u*P*e,2*u*B+W*E+k*P*e]])
    actual=R[:,:2].subs({a:-j,b:0,c:c0+B,d:d0+E},simultaneous=True)
    assert (actual-plane.subs(e,1)).applyfunc(sp.expand).is_zero_matrix
    assert sp.expand(plane[:2,:].det()+B*B+j*E*E+P*E*e)==0
    lam,mu=sp.symbols('lam mu')
    H=k*lam**3-3*u*lam*lam*mu-(2*v+k*j)*lam*mu*mu+j*u*mu**3
    parameter=plane.subs({B:P*lam*mu,E:P*mu*mu,e:-lam*lam-j*mu*mu},simultaneous=True)
    assert sp.expand(parameter.extract([0,2],[0,1]).det()+P*P*mu*H)==0
    assert sp.expand(parameter.extract([1,2],[0,1]).det()-P*P*lam*H)==0
    assert sp.expand(sp.hessian(B*B+j*E*E+P*E*e,(B,E,e)).det()+2*P*P)==0
    # H identically zero forces k=u=v=0, which forces P=0 for every j.
    assert sp.expand(P.subs({k:0,u:0,v:0}))==0

    zeta=sp.symbols('zeta')
    cover={j:-zeta*zeta,v:k*zeta*zeta-2*u*zeta}
    assert sp.expand(P.subs(cover,simultaneous=True))==0
    p0=plane.subs(cover,simultaneous=True)
    assert sp.expand(p0[:2,:].det()+B*B-zeta*zeta*E*E)==0
    assert sp.expand(p0.extract([0,2],[0,1]).det().subs(B,zeta*E))==0
    assert sp.expand(p0.extract([0,2],[0,1]).det().subs(B,-zeta*E)-8*u*zeta*zeta*E*E)==0
    assert sp.expand((c0-zeta*d0).subs(cover,simultaneous=True))==0
    assert sp.expand(c0.subs(cover,simultaneous=True).subs(u,0))==0
    assert sp.expand(d0.subs(cover,simultaneous=True).subs(u,0))==0
    assert sp.expand(H.subs(cover,simultaneous=True).subs({lam:-zeta,mu:1})+8*u*zeta*zeta)==0

    # e=0,d=1. Both successive pivots are rational constants.
    M=T.subs({e:0,d:1})
    R=(M-M[:,3]*M[2,:]).applyfunc(sp.expand)
    R=(R-R[:,1]*R[0,:]).applyfunc(sp.expand)
    assert R[1,14]==b*b
    assert sp.expand(R[3,2]+a+b*u-b*k*c)==0
    R=R.subs({a:0,b:0})
    assert sp.expand(R[3,15]+c*c+j)==0
    assert sp.expand(R[3,0]-H.subs({lam:c,mu:1}))==0

    # e=d=0,c=1 is empty without dividing by k.
    M=T.subs({e:0,d:0,c:1})
    R=(M-M[:,0]*M[0,:]).applyfunc(sp.expand)
    assert R[2,1]==-1
    R=(R+R[:,1]*R[2,:]).applyfunc(sp.expand)
    assert R[3,3]==-k and R[3,26]==b
    assert R[3,2]==-a+2*u*b
    assert R[3,15].subs({a:0,b:0,k:0})==-1

    # The last projective line contains Pb and the infinity of M only.
    M=T.subs({e:0,d:0,c:0,b:1})
    pivot=M.extract([1,2],[2,14]);assert pivot.det()==-1
    R=(M-M[:,[2,14]]*pivot.inv()*M[[1,2],:]).applyfunc(sp.expand)
    assert sp.expand(R[3,0]+a**3*(a+u))==0
    assert R[3,1]==-k*a**3
    at_a=T.subs({a:1,b:0,c:0,d:0,e:0})
    assert abs(at_a.extract([1,2,3],[0,2,14]).det())==1
    # The universal k=0 line contains the distinguished D3 point.
    assert sp.expand((c0+u*v).subs(k,0))==0
    assert sp.expand((d0-2*u*u).subs(k,0))==0
    print('Principal plane, cubic on conic, root lines and every projective boundary PASS',flush=True)


def verify_quartics():
    zeta=sp.symbols('zeta')
    cases=[('triangular',{jet:0,g12:0},62),
        ('P=0',{jet:0,j:-zeta*zeta,v:g12*zeta*zeta-2*u*zeta},63),
        ('two residual lines',{jet:0,j:-zeta*zeta,v:g12*zeta*zeta,u:0},61),
        ('triangular P=0',{jet:0,g12:0,j:-zeta*zeta,v:-2*u*zeta},61)]
    for name,sub,rank in cases:
        data=model()
        data['inputs']=[sp.expand(f.subs(sub,simultaneous=True)) for f in data['inputs']]
        data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))-
            {t,U,V},key=sp.default_sort_key))
        operator,_,denominator,_=relation_operator(data,4,with_kernel=False)
        assert denominator==1
        cert={}
        rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,native=True)
        assert cert['rank']==rank and len(rows)==70-rank
        assert cert['original_operator_kernel_verified']
        print(name,'original I4',operator.shape,'rank',rank,'kernel',70-rank,'PASS',flush=True)


if __name__=='__main__':
    verify_support()
    verify_quartics()
    print('Cusp mother infinity, all zero genuine normal jets: exact certificate PASS',flush=True)
