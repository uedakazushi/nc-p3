#!/usr/bin/env python3
"""Primitive checks for triangular gluing with an infinite residual root.

2026-12-03 / v2.  Finite r,tau, r*tau*(r-tau)!=0; ramified pencil
<U^2,V^2>.  The joint matrix is [[u,0],[v,w]].  Node gluing is
invertible and the real-window residue condition is u*w=r/tau.
For the cusp the residue condition is u+w=1/r-1/tau.

The complete H5 checks are valid before imposing these necessary
equations.  The common-relation-zero and three-common-factor arguments
then cover all lower triangular matrices, including a double root at
infinity.  The general-joint constructor verifies exact H5 and the
fixed one-dimensional evaluation constraint, but does not exclude
matrices with nonzero upper-right entry.  Only SymPy is required.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s

r,tau,u,v,w,h=s.symbols('r tau u v w h')
UPPER_RIGHT=s.symbols('g12')
t,U,V=s.symbols('t U V')


def primitive_coefficients(poly,eps):
    poly=s.Poly(poly,t,U,V)
    return s.Matrix([poly.coeff_monomial(t**i*U**2) for i in range(2)]
          +[poly.coeff_monomial(t**i*U*V) for i in range(4)]
          +[poly.coeff_monomial(t**(eps+i)*V**2) for i in range(4)])


def model(kind='node',double=False,verify=True):
    if kind not in ('node','cusp'):raise ValueError('kind must be node or cusp')
    eps=1 if kind=='node' else 2;target=3 if kind=='node' else 1
    n=tau**eps;gamma_u=1+u*t**target;gamma_w=1+w*t**target
    gamma_old=1+t**3 if kind=='node' else s.Integer(1)
    old=[(t-r)*U,gamma_old*V,t**eps*V,t**(eps+1)*V]
    raw=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=raw[0]+raw[1]*t
    beta=sum(raw[2+i]*t**i for i in range(4))
    delta=sum(raw[6+i]*t**i for i in range(4))
    conditions=[raw[2+target]-u*raw[2],
                raw[6+target]-v*raw[2]-w*raw[6],
                beta.subs(t,r),A.subs(t,tau),
                beta.subs(t,tau) if double else h*beta.subs(t,tau)+n*delta.subs(t,tau)]
    constraints=s.Matrix(conditions).jacobian(raw)
    if not double:
        beta_1=t**eps*(t-r)
        beta_2=gamma_u-gamma_u.subs(t,r)*t**eps/r**eps
        delta_1=t**eps*(t-tau)
        delta_2=gamma_w-gamma_w.subs(t,tau)*t**eps/n
        inputs=[(tau-t)*U**2,t**eps*delta_1*V**2,t**eps*delta_2*V**2]
        for beta_i in (beta_1,beta_2):
            bzero=beta_i.subs(t,0)
            delta_i=v*bzero*t**target-(v*bzero*tau**target+h*beta_i.subs(t,tau)/n)*t**eps/n
            inputs.append(beta_i*U*V+t**eps*delta_i*V**2)
        columns=[0,2+eps,2+target,6+eps,6+target]
        expected_constraint=r**eps*tau**(2*eps)
        frame_monomials=[U**2,t**(2*eps+1)*V**2,t**eps*V**2,t**(eps+1)*U*V,U*V]
        expected_frame=tau
    else:
        linear=(1+u*r*tau*t) if kind=='node' else (1+(u+1/r+1/tau)*t)
        beta_double=(t-r)*(t-tau)*linear
        inputs=[(tau-t)*U**2,t**eps*gamma_w*V**2,t**(2*eps)*V**2,
                t**(2*eps+1)*V**2,beta_double*U*V+v*r*tau*t**(eps+target)*V**2]
        columns=[0,2+eps,3+eps,2+target,6+target]
        expected_constraint=r**eps*tau**eps*(r-tau)
        frame_monomials=[U**2,t**eps*V**2,t**(2*eps)*V**2,t**(2*eps+1)*V**2,U*V]
        expected_frame=r*tau**2
    inputs=list(map(s.factor,inputs))
    constraint_minor=s.factor(constraints[:,columns].det())
    frame=s.Matrix([[s.Poly(g,t,U,V).coeff_monomial(mon) for g in inputs]
                    for mon in frame_monomials])
    frame_minor=s.factor(frame.det())
    if verify:
        assert s.factor(constraint_minor-expected_constraint)==0
        assert s.factor(frame_minor-expected_frame)==0
        for g in inputs:
            assert (constraints*primitive_coefficients(g,eps)).applyfunc(s.factor).is_zero_matrix
            assert s.factor(g.subs({t:tau,U:1,V:0},simultaneous=True))==0
            if double:
                assert s.factor(s.diff(g,V).subs({t:tau,U:1,V:0},simultaneous=True))==0
            else:
                assert s.factor(g.subs({t:tau,U:h,V:1},simultaneous=True))==0
        assert s.factor(inputs[0].subs(t,r)-(tau-r)*U**2)==0
        pure=inputs[2] if double else inputs[1]
        expected=r**(2*eps)*V**2 if double else r**(2*eps)*(r-tau)*V**2
        assert s.factor(pure.subs(t,r)-expected)==0
    return {'kind':kind,'double':double,'weight':eps,'target':target,
            'source_variables':(t,U,V),'variables':s.symbols('a b c d e'),
            'inputs':inputs,'old_kernel':old,'constraints':constraints,
            'constraint_columns':columns,'constraint_minor':constraint_minor,
            'frame_monomials':frame_monomials,'frame_minor':frame_minor}


def verify_common_factor(data):
    eps=data['weight'];old=data['old_kernel'];n=tau**eps
    exceptional=1 if data['kind']=='node' else 0
    if data['double']:
        kernel_subspace=old[1:]
        coefficient_frame=s.Matrix([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])
        rows=[1,2,3]
    else:
        gamma=1+t**3 if data['kind']=='node' else s.Integer(1)
        kernel_subspace=[old[0]-(tau-r)*h*old[2]/n,
                         old[1]-gamma.subs(t,tau)*old[2]/n,
                         old[3]-tau*old[2]]
        coefficient_frame=s.Matrix([[1,0,0],[0,1,0],
                 [-(tau-r)*h/n,-gamma.subs(t,tau)/n,-tau],[0,0,1]])
        rows=[0,1,3]
    assert coefficient_frame[rows,:].det()==1
    common=t**eps*V
    specialized=data['constraints'].subs(w,exceptional)
    for kernel in kernel_subspace:
        section=s.expand(common*kernel)
        assert (specialized*primitive_coefficients(section,eps)).applyfunc(s.factor).is_zero_matrix
    return {'joint_second_eigenvalue':exceptional,'common_factor':str(common),
            'kernel_subspace_dimension':3,'independence_minor':'1',
            'all_five_original_conditions':'PASS',
            'double_root_second_condition':'kappa_0 coefficient zero' if data['double'] else 'finite remaining-root evaluation zero'}


def verify_direction_obstruction(kind):
    if kind=='node':
        linear=1+r*r*t;target=3
        residue=r-tau*u*w
        expected=r*tau*u*(w-1)
    else:
        linear=1+2*t/r;target=1
        residue=tau-r-r*tau*(u+w)
        expected=r*tau*w
    p=(t-r)**2*linear
    beta=(t-r)*(t-tau)*linear
    assert s.expand((tau-t)*p+(t-r)*beta)==0
    p=s.Poly(p,t);beta=s.Poly(beta,t)
    if kind=='node':assert s.expand(p.coeff_monomial(t**3)-p.coeff_monomial(1))==0
    else:assert p.coeff_monomial(t)==0
    critical=s.factor(beta.coeff_monomial(t**target)-u*beta.coeff_monomial(1))
    remainder=s.expand(critical-expected)
    assert s.expand(remainder-(r*residue if kind=='node' else residue))==0
    return {'critical_joint_difference':str(critical),
            'on_necessary_residue_locus':str(expected),
            'common_zero_branch':'w!=1' if kind=='node' else 'w!=0',
            'exceptional_common_factor_branch':'w=1' if kind=='node' else 'w=0',
            'exact_polynomial_identity_mod_residue':'PASS'}


def general_model(kind='node',double=False,verify=True):
    """An all-parameter H5 frame for [[u,g12],[v,w]], including g12=0.

    Only r,tau,r-tau are inverted.  The first input is (tau-t)*U^2;
    all other inputs have U degree at most one.  The free raw
    coefficient projection is diag(-1,1,1,1,1), so the frame never
    degenerates, independently of the joint matrix.
    """
    lower=model(kind,double,verify=False)
    constraints=lower['constraints'].copy();constraints[0,6]=-UPPER_RIGHT
    pivots=lower['constraint_columns']
    free=[i for i in range(10) if i not in pivots]
    assert free[0]==1  # A1 is the first free coefficient.
    diagonal=s.diag(-1,1,1,1,1)
    solved=-constraints[:,pivots].inv()*constraints[:,free]*diagonal
    frame=s.zeros(10,5)
    for j,index in enumerate(free):frame[index,j]=diagonal[j,j]
    for i,index in enumerate(pivots):
        for j in range(5):frame[index,j]=s.factor(solved[i,j])
    eps=lower['weight']
    monomials=[U*U,t*U*U]+[t**i*U*V for i in range(4)]
    monomials += [t**(eps+i)*V*V for i in range(4)]
    inputs=[s.factor(sum(frame[i,j]*monomials[i] for i in range(10))) for j in range(5)]
    actual_minor=s.factor(constraints[:,pivots].det())
    if verify:
        assert s.factor(actual_minor-lower['constraint_minor'])==0
        assert (constraints*frame).applyfunc(s.factor).is_zero_matrix
        assert frame[free,:]==diagonal
        assert s.expand(inputs[0]-(tau-t)*U**2)==0
        assert all(s.Poly(g,U).degree()<=1 for g in inputs[1:])
        for entry in frame:
            for factor,_ in s.factor_list(s.denom(entry),r,tau,h,u,v,w,UPPER_RIGHT)[1]:
                assert s.Poly(r*tau*(r-tau),r,tau,h,u,v,w,UPPER_RIGHT).rem(
                       s.Poly(factor,r,tau,h,u,v,w,UPPER_RIGHT)).is_zero
    return {'kind':kind,'double':double,'weight':eps,'source_variables':(t,U,V),
            'variables':lower['variables'],'joint_matrix':s.Matrix([[u,UPPER_RIGHT],[v,w]]),
            'inputs':inputs,'old_kernel':lower['old_kernel'],'constraints':constraints,
            'constraint_columns':pivots,'constraint_minor':actual_minor,
            'coefficient_frame':frame,'free_columns':free,'free_coefficient_minor':s.Integer(-1)}


def verify_general_evaluation_direction(kind):
    if kind=='node':
        direction=s.Matrix([0,r*r,r**4-2*r,1-2*r**3])
        old=[1+t**3,t,t*t];linear=1+r*r*t
    else:
        direction=s.Matrix([0,r*r,-3,2/r])
        old=[1,t*t,t**3];linear=1+2*t/r
    p=sum(direction[i+1]*old[i] for i in range(3))
    assert s.factor(p-(t-r)**2*linear)==0
    beta=(t-r)*(t-tau)*linear
    assert s.factor((tau-t)*p+(t-r)*beta)==0
    assert s.factor(beta.subs(t,r))==0
    assert direction[1]==r*r
    alpha,beta_change=s.symbols('alpha beta_change',nonzero=True)
    change=s.Matrix([[alpha,0],[beta_change,1]])
    joint=s.Matrix([[u,UPPER_RIGHT],[v,w]])
    transformed=change*joint*change.inv()
    assert s.factor(transformed[0,1]-alpha*UPPER_RIGHT)==0
    return {'evaluation_direction':[str(entry) for entry in direction],
            'direction_nonzero_coordinate':'r^2',
            'old_direction_expansion_and_leading_relation':'PASS',
            'affine_change_upper_right':'alpha*g12',
            'necessary_only':'All homogeneous relation evaluations lie in this line. The nontriangular family is not excluded.'}


def verify():
    results=[]
    for kind in ('node','cusp'):
        for double in (False,True):
            data=model(kind,double)
            general=general_model(kind,double)
            results.append({'kind':kind,'double_infinite_root':double,
                            'input_dimension':5,'constraint_columns':data['constraint_columns'],
                            'constraint_minor':str(data['constraint_minor']),
                            'frame_minor':str(data['frame_minor']),
                            'no_H5_rank_jump':'PASS',
                            'general_joint_H5':{'constraint_minor':str(general['constraint_minor']),
                                 'free_columns':general['free_columns'],
                                 'free_coefficient_minor':'-1','no_matrix_parameter_inverted':'PASS'},
                            'common_factor_case':verify_common_factor(data)})
    return {'date':'2026-12-03','version':2,
            'domain':'r*tau*(r-tau)!=0; lower triangular joint matrix; residual infinity plus a finite or infinite root',
            'direction_obstructions':{kind:verify_direction_obstruction(kind) for kind in ('node','cusp')},
            'general_joint_evaluation_lines':{kind:verify_general_evaluation_direction(kind) for kind in ('node','cusp')},
            'models':results,
            'scope':'Primitive H5, exact common-factor inclusion, and coefficient identities for the written all-centre exclusion proof. No claim about G12!=0, same-centre jets or AS existence.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all triangular infinite-root H5 charts and both exhaustive obstruction branches.')


if __name__=='__main__':main()
