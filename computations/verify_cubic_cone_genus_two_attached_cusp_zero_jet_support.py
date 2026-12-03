#!/usr/bin/env python3
"""The complete zero-normal-jet support bound at an attached cusp.

2026-12-03 / v1.  Every coefficient is reconstructed from the original
five sections.  All projective boundaries, repeated roots and triangular
joint parameters are retained.  Polynomial kernels certify generic ranks
and hence specialization lower bounds, not specialization of a chosen frame.
"""
from __future__ import annotations

import sympy as sp
import cubic_cone_genus_two_attached_general as src
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_attached_cusp_relations import relations
from verify_cubic_cone_genus_two_attached_cusp_nonzero_jet_support import schur,restricted_operator


def verify_support():
    data,_,_,L,_=relations(1)
    _,_,_,N,_=relations(2)
    a,b,c,d,e=data['variables']
    u,k,v,j=src.u,src.g12,src.v,src.j
    all_relations=L.row_join(N).subs(src.jet,0)
    affine=all_relations.subs(d,1)
    assert affine[1,2]==1
    R=(affine.extract([0,2,3],range(28))-
       affine.extract([0,2,3],[2])*affine[1,:]).applyfunc(sp.expand)
    Q=a+c+j
    assert R[:,3]==sp.Matrix([0,-Q,c])
    b0=(3-u)*j*k+(u+3)*v
    e0=-2*u*u-6*u-j*k*k-k*v
    plane={b:3*k*(u-1)*a+3*k*u*c+2*u*j*k+(u+3)*v,
           e:3*k*k*(a+c)-2*u*u-6*u+2*j*k*k-k*v}
    assert sp.expand(R[0,0].subs(plane,simultaneous=True))==0
    assert sp.expand(R[0,1].subs(plane,simultaneous=True))==0
    forced=R.subs(plane,simultaneous=True)
    assert sp.expand(forced[0,4+23]+k*Q)==0
    assert sp.expand(forced[0,4+10]+k*(2*Q+c))==0
    assert sp.expand(forced[0,4+20]+(u+2)*Q+c)==0
    # Thus Q,c not both zero forces k=0 and the additional line M.
    h=sp.symbols('h')
    line={k:0,a:(u+3)*h-j,c:-(u+2)*h,b:(u+3)*v,e:-2*u*(u+3)}
    assert all(sp.expand(x.subs(line,simultaneous=True))==0 for x in R[0,:])

    # The principal plane a=-jd,c=0 and its exact reduced linear matrix.
    B,E=sp.symbols('B E')
    W=v+j*k
    P=sp.expand(W*W+4*j*u*u)
    plane_matrix=sp.Matrix([[B,E],[P*d-j*E,B],
        [W*B+(1-2*u)*j*E+(u+2)*P*d,
         -(2*u+1)*B-W*E+k*P*d]])
    actual=R[:,:2].subs({a:-j,c:0,b:b0+B,e:e0+E},simultaneous=True)
    assert (actual-plane_matrix.subs(d,1)).applyfunc(sp.expand).is_zero_matrix
    assert sp.expand(plane_matrix[:2,:].det()-(B*B+j*E*E-P*E*d))==0
    lam,mu=sp.symbols('lam mu')
    H=k*lam**3-3*(u+1)*lam*lam*mu-(2*v+j*k)*lam*mu*mu+(u-3)*j*mu**3
    parametrized=plane_matrix.subs({B:P*lam*mu,E:P*mu*mu,d:lam*lam+j*mu*mu},simultaneous=True)
    assert sp.expand(parametrized.extract([0,2],[0,1]).det()-P*P*mu*H)==0
    assert sp.expand(parametrized.extract([1,2],[0,1]).det()-P*P*lam*H)==0
    assert sp.expand(sp.hessian(B*B+j*E*E-P*E*d,(B,E,d)).det()+2*P*P)==0
    # H identically zero forces k=0,u=-1,v=j=0, and hence P=0.
    assert sp.expand(H.subs({k:0,u:-1,v:0}))==-4*j*mu**3

    # All P=0 parameters are covered by this finite root chart, including zeta=0.
    zeta=sp.symbols('zeta')
    cover={j:-zeta*zeta,v:k*zeta*zeta-2*u*zeta}
    assert sp.expand(P.subs(cover,simultaneous=True))==0
    p0=plane_matrix.subs(cover,simultaneous=True)
    assert sp.expand(p0[:2,:].det()-(B*B-zeta*zeta*E*E))==0
    assert sp.expand(p0.extract([0,2],[0,1]).det().subs(B,zeta*E))==0
    assert sp.expand(p0.extract([0,2],[0,1]).det().subs(B,-zeta*E)+8*u*zeta*zeta*E*E)==0
    assert sp.expand((b0-zeta*e0).subs(cover,simultaneous=True))==0
    assert sp.expand(b0.subs(cover,simultaneous=True).subs(u,0))==0
    assert sp.expand(e0.subs(cover,simultaneous=True).subs(u,0))==0

    # d=0,e=1: a=c=0, q(b)=0 and H(b,1)=0.
    boundary=schur(all_relations.subs({d:0,e:1},simultaneous=True),[0,2],[1,2])
    forced={a:(u-k*b)*h,c:(1-u+k*b)*h}
    assert sp.expand(boundary[0,4+9].subs(forced,simultaneous=True)-h*h)==0
    boundary=boundary.subs({a:0,c:0},simultaneous=True)
    assert sp.expand(boundary[1,4+11]+b*b+j)==0
    assert sp.expand(boundary[1,0]+H.subs({lam:b,mu:1})+3*(b*b+j))==0
    # d=e=0,b=1 is empty, both with and without k^{-1}.
    boundary=all_relations.subs({d:0,e:0,b:1},simultaneous=True)
    S=schur(boundary,[0,3],[0,2])
    assert sp.expand(S[1,3]+a+c)==0
    assert sp.expand(S[1,1].subs(c,-a)-3*k*a-1)==0
    assert sp.cancel(S[1,4+11].subs({a:-1/(3*k),c:1/(3*k)},simultaneous=True)+sp.Rational(1,3))==0
    assert schur(boundary.subs(k,0),[0,2],[0,1])[1,4+11]==-1
    # The homogeneous last chart gives Pc and, only for k=0, the infinity of M.
    boundary=all_relations.subs({d:0,e:0,b:0},simultaneous=True)
    assert sp.expand(boundary.extract([1,2,3],[0,1,3]).det()-3*k*a**3)==0
    assert sp.expand(boundary.subs(k,0).extract([1,2,3],[0,3,4+9]).det()+
                     a**3*((u+2)*a+(u+3)*c))==0
    # The distinguished D3 point is on every line used in the P=0 count.
    assert sp.expand(((u+2)*(a+j*d)+(u+3)*c).subs({a:-j,d:1,c:0}))==0
    assert sp.expand((b0-(u+3)*v).subs(k,0))==0
    assert sp.expand((e0+2*u*(u+3)).subs(k,0))==0
    return True


def verify_quartics():
    zeta=sp.symbols('zeta')
    k,u,v,j=src.g12,src.u,src.v,src.j
    cases=[('triangular',{src.jet:0,k:0},62,8),
        ('P=0',{src.jet:0,j:-zeta*zeta,v:k*zeta*zeta-2*u*zeta},63,7),
        ('two residual lines',{src.jet:0,j:-zeta*zeta,v:k*zeta*zeta,u:0},61,9),
        ('triangular P=0',{src.jet:0,k:0,j:-zeta*zeta,v:-2*u*zeta},61,9)]
    for name,sub,rank,dimension in cases:
        data,operator,_,_=restricted_operator(sub,4)
        cert={}
        rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,native=True)
        assert cert['rank']==rank and len(rows)==dimension
        assert cert['original_operator_kernel_verified']
        print(name,'original I4 rank',rank,'kernel',dimension,'PASS',flush=True)
    return True


if __name__=='__main__':
    verify_support()
    print('Zero jet: principal plane, cubic on conic, universal line, all boundaries PASS',flush=True)
    verify_quartics()
    print('Attached cusp zero-jet support and original quartic certificates PASS',flush=True)
