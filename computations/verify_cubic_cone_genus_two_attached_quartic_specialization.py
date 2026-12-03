#!/usr/bin/env python3
"""Check the ORIGINAL coefficient families used for attached specialization.

2026-12-03 / v1.  The existence of a Jacobian-dependent five-plane follows
from the proved proper Grassmann incidence, not from specializing a chosen
generic kernel basis.  This file checks the divided differences, joint
residues, and invertible H5 constraint minors at every special parameter.
"""
import sympy as sp
import cubic_cone_genus_two_attached_general as finite
import cubic_cone_genus_two_cusp_attached_infinite as infinite


def finite_family(kind,joint):
    data=finite.model(kind,joint)
    e=sp.Symbol('epsilon')
    r=data['r'];tau=r+e;weight=data['weight']
    raw=data['raw_variables'];t=finite.t
    A=raw[0]+raw[1]*t
    B=sum(raw[2+i]*t**i for i in range(4))
    C=sum(raw[6+i]*t**i for i in range(4))
    G=data['joint_matrix']
    if kind=='node':
        moving=sp.diag(r/tau,1)*G
        assert sp.cancel(moving.det()-r/tau)==0
        target=3
    else:
        moving=G+sp.diag(1/r-1/tau,0)
        assert sp.cancel(sp.trace(moving)-(1/r-1/tau))==0
        target=1
    difference=sp.cancel((B.subs(t,tau)-B.subs(t,r))/e)
    assert not sp.denom(difference).has(e)
    conditions=[raw[2+target]-moving[0,0]*raw[2]-moving[0,1]*raw[6],
                raw[6+target]-moving[1,0]*raw[2]-moving[1,1]*raw[6],
                B.subs(t,r),
                C.subs(t,tau)-finite.j*tau**weight*A.subs(t,tau),
                difference-finite.jet*tau**weight*A.subs(t,tau)]
    matrix=sp.Matrix(conditions).jacobian(raw)
    assert (matrix.subs(e,0)-data['constraints']).applyfunc(sp.cancel).is_zero_matrix
    minor_at_zero=sp.factor(matrix[:,data['constraint_columns']].subs(e,0).det())
    assert minor_at_zero==data['constraint_minor']
    original_value=B.subs(t,tau)-finite.jet*e*tau**weight*A.subs(t,tau)
    assert sp.cancel(original_value-conditions[2]-e*conditions[4])==0
    return matrix,minor_at_zero


def infinite_family():
    data=infinite.model();raw=data['raw_variables'];e=sp.Symbol('epsilon')
    A=raw[1]+e*raw[0]
    B=raw[5]+e*raw[4]+e**2*raw[3]+e**3*raw[2]
    C=raw[9]+e*raw[8]+e**2*raw[7]+e**3*raw[6]
    moving=data['joint_matrix']-sp.diag(e,0)
    assert sp.trace(moving)==-e
    conditions=[raw[3]-moving[0,0]*raw[2]-moving[0,1]*raw[6],
                raw[7]-moving[1,0]*raw[2]-moving[1,1]*raw[6],
                raw[5],C-infinite.j*A,
                sp.cancel((B-raw[5])/e)-infinite.jet*A]
    matrix=sp.Matrix(conditions).jacobian(raw)
    assert (matrix.subs(e,0)-data['constraints']).applyfunc(sp.expand).is_zero_matrix
    assert matrix[:,data['constraint_columns']].subs(e,0).det()==1
    assert sp.expand(B-infinite.jet*e*A-conditions[2]-e*conditions[4])==0
    return matrix


if __name__=='__main__':
    for kind,joint in [('node','normalized'),('node','triangular'),('cusp','general')]:
        _,minor=finite_family(kind,joint)
        print(kind,joint,'genuine-jet divided-difference family PASS; special minor',minor)
    infinite_family()
    print('cusp infinity genuine-jet family PASS; special minor 1')
