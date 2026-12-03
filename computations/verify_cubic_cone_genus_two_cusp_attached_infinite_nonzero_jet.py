#!/usr/bin/env python3
"""Exact all-joint exclusion data for the cusp infinity attached nonzero jet.

2026-12-03 / v1.  Rebuilds all original relations, checks the selected
Schur identities and all projective boundary charts, and reconstructs
the original quartic kernels on the line and three exceptional families.
The mathematical support/mark argument is in the corresponding TeX.
"""
from __future__ import annotations

import sympy as sp
from cubic_cone_genus_two_cusp_attached_infinite import (
    model,relation_operator,t,U,V,Y,u,g12,v,j,jet)
from verify_cubic_cone_genus_two_cusp_attached_infinite_relations import relations
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def polynomials(z,x):
    g=g12;lam=u**2+g*v
    A=v+2*u*z-g*z**2
    Q=z**2-A+j
    F=g*(g-1)*z**3+3*u*(1-g)*z**2+(g*(j-v)+2*(u**2+v))*z+u*(v-j)
    H=Q*x+A*((u+z)*(g*z-u)-lam)+j*(u**2+lam)+v**2+u*z*(v-g*j)
    return tuple(sp.expand(f) for f in (A,Q,F,H))


def verify_support():
    _,L,N,_=relations();a,b,c,d,e=Y
    # Normalization uses only the assumed nonzero normal jet.
    data=model();replacement={jet:1,j:j/jet**2,g12:jet*g12,v:v/jet}
    for f,target,weight in zip(data['inputs'],data['inputs'],[jet**2,jet**2,jet,1,1]):
        assert sp.cancel(f.subs(U,jet*U)-weight*target.subs(replacement,simultaneous=True))==0
    T=L.row_join(N).subs(jet,1)
    M=T.subs(e,1)
    E=(M+M[:,3]*M[1,:]).applyfunc(sp.expand)
    A,Q,F,H=polynomials(b,d)
    first=E[2,27]+b*E[0,27]
    second=E[3,27]-(a+j)*E[0,27]
    assert sp.expand(first-(A-a-j))==0
    assert sp.expand(second-(b*d-c+(a+j)*(g12*b-u)))==0
    substitution={a:A-j,c:b*d+A*(g12*b-u)}
    assert sp.expand((E[2,26]+b*E[0,26]).subs(substitution,simultaneous=True)+F)==0
    assert sp.expand((E[2,0]+b*E[0,0]).subs(substitution,simultaneous=True)-H)==0
    qsub={j:v+2*u*b-(g12+1)*b**2}
    assert sp.expand(F.subs(qsub)-2*b*A)==0
    assert sp.expand(H.subs(qsub)+(A-2*v)*A)==0

    # e=0,d=1: L4 is the first unit pivot; L2 then has leading entry 1.
    M=T.subs({e:0,d:1});E=(M-M[:,3]*M[2,:]).applyfunc(sp.expand)
    R=(E-E[:,1]*E[0,:]).applyfunc(sp.expand)
    assert R[1,14]==b**2
    assert sp.expand(R[3,2]+a+b*u-b*g12*c)==0
    R=R.subs({a:0,b:0})
    _,Qc,Fc,_=polynomials(c,d)
    assert sp.expand(R[3,0]+Fc)==0
    assert sp.expand(R[3,15]+Qc)==0

    # e=d=0,c=1, g12 != 0. The two chosen columns have minor -g12.
    M=T.subs({e:0,d:0,c:1})
    E=(M-M[:,0]*M[0,:]).applyfunc(sp.expand)
    assert E[1,1]==-b*g12 and E[2,1]==g12-1
    assert E[2,14]==-a**2
    # At g12=0, column 1 instead has the constant pivot -1.
    E0=E.subs(g12,0)
    R=(E0+E0[:,1]*E0[2,:]).applyfunc(sp.expand)
    assert R[1,14]==b**2 and R[3,2]==-a+2*u*b
    assert R[3,15].subs({a:0,b:0})==-1

    # Last line e=d=c=0,b=1: columns 2,14 have a constant two-row minor.
    M=T.subs({e:0,d:0,c:0,b:1})
    pivot=M.extract([1,2],[2,14]);assert pivot.det()==-1
    R=(M-M[:,[2,14]]*pivot.inv()*M[[1,2],:]).applyfunc(sp.expand)
    assert sp.expand(R[3,0]+a**3*(a+u))==0 and R[3,1]==-g12*a**3
    at_a=T.subs({a:1,b:0,c:0,d:0,e:0})
    assert abs(at_a.extract([1,2,3],[0,2,14]).det())==1

    # Exhaustive coefficient split of F identically zero.
    coefficients=sp.Poly(F,b).all_coeffs()
    expected=[g12**2-g12,3*u-3*g12*u,
              g12*j-g12*v+2*u**2+2*v,u*(v-j)]
    assert len(coefficients)==4 and all(sp.expand(x-y)==0 for x,y in zip(coefficients,expected))
    scalar={g12:0,u:0,v:0}
    special_a={g12:1,u:0,v:-j}
    special_b={g12:1,j:-u**2,v:-u**2}
    assert sp.expand(H.subs(scalar,simultaneous=True)-d*(b*b+j))==0
    assert sp.expand(H.subs(special_a,simultaneous=True)-(b*b+j)*(2*d-b*b-j))==0
    assert sp.expand(H.subs(special_b,simultaneous=True)-(b-u)*(2*d*b-(b-u)**2*(b+u)))==0
    print('Original Schur support, all projective boundaries and three exceptional strata PASS',flush=True)


def verify_quartics():
    z=sp.Symbol('zeta')
    cases=[('line',{jet:1,j:-z*z,v:g12*z*z-2*u*z},63),
           ('scalar',{jet:1,g12:0,u:0,v:0},59),
           ('special A',{jet:1,g12:1,u:0,v:-j},54),
           ('special B',{jet:1,g12:1,j:-u*u,v:-u*u},54)]
    for name,replacement,rank in cases:
        data=model()
        data['inputs']=[sp.expand(f.subs(replacement,simultaneous=True)) for f in data['inputs']]
        data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
                                      -{t,U,V},key=sp.default_sort_key))
        M,_,den,_=relation_operator(data,4,with_kernel=False)
        assert den==1
        certificate={}
        polynomial_kernel_flint(M,data['parameters'],certificate=certificate,native=True)
        assert certificate['rank']==rank
        assert certificate['original_operator_kernel_verified']
        print(name,'original I4',M.shape,'generic rank',rank,
              'uniform lower bound',70-rank,'PASS',flush=True)


if __name__=='__main__':
    verify_support()
    verify_quartics()
    print('Cusp mother infinity, all nonzero genuine normal jets: exact support/quartic data PASS')
