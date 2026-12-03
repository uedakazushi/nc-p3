#!/usr/bin/env python3
"""Polynomial common-double-centre model containing all monic n0=0 charts.

2026-12-03 / v1.  The five sections have no parameter denominators.  The
comparison with split/monic, two_chains/monic and one_chain/finite is by
explicit basis matrices whose determinants are geometric chart units.
Other points of this affine parameter space are abstract models only.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_zero as original
from cubic_cone_genus_two_attached_general import relation_operator

t,U,V=original.t,original.U,original.V
S,P,p,q,m,n,u,k,w=sp.symbols('S P p q m n u k w')
Y=original.Y


def model(verify=True):
    R=1-S*t+P*t**2
    B=t*U**2+t**2*(p+q*t)*U*V+t**4*(m+n*t)*V**2
    A=sp.expand(B/t+R*((u-p)*t*U*V+(1-k*t)*V**2))
    inputs=[A,B,R*((1+(k+S)*t)*U*V+w*t*V**2),
            t**2*R*V**2,t**3*R*V**2]
    inputs=list(map(sp.expand,inputs))
    frame=sp.Matrix.hstack(*[original.coefficients(f) for f in inputs])
    joint=sp.Matrix([[u,k],[-S-k,w]])
    if verify:
        original.zero(frame[[0,1,2,8,9],:].det()-1)
        for f in inputs:
            cf=original.coefficients(f)
            original.zero(cf[6]-cf[0])
            original.zero(sp.Matrix([cf[3],cf[7]])-joint*sp.Matrix([cf[0],cf[2]]))
    return dict(kind='cusp_double_joint_compact',pattern='monic_polynomial',
        variables=Y,source_variables=(t,U,V),parameters=(S,P,p,q,m,n,u,k,w),
        unit_factors=(),inputs=inputs,old_kernel=[t*U,V,t**2*V,t**3*V],
        coefficient_frame=frame,joint_matrix=joint,residual_factor=R,
        scope='Polynomial extension; geometric monic charts identified separately')


def comparison(pattern,verify=True):
    """Return original data, compact parameter map, and original-to-new basis."""
    rho,tau=original.rho,original.tau
    if pattern=='split':
        data=original.reduced_model('split','monic')
        delta=rho-tau
        change={S:rho+tau,P:rho*tau,
                p:(original.b1-original.b2)/delta,
                q:(rho*original.b2-tau*original.b1)/delta,
                m:(original.c1-original.c2)/delta,
                n:(rho*original.c2-tau*original.c1)/delta}
        basis=sp.eye(5);basis[:2,:2]=sp.Matrix([[rho,1],[tau,1]])
        expected_determinant=delta
    elif pattern=='two_chains':
        data=original.reduced_model('two_chains','monic')
        change={S:2*rho,P:rho**2,p:original.qdb,
                q:original.qb-rho*original.qdb,m:original.qdc,
                n:original.qc-rho*original.qdc}
        basis=sp.eye(5);expected_determinant=sp.Integer(1)
    elif pattern=='one_chain':
        data=original.reduced_model('one_chain','finite')
        bp=original.gamma/original.beta**2
        cp=-original.point*bp-1/original.beta
        change={S:2*rho,P:rho**2,p:bp,q:-2*original.point-rho*bp,
                m:cp,n:original.point**2-rho*cp}
        basis=sp.eye(5);expected_determinant=sp.Integer(1)
    else:raise ValueError(pattern)
    change.update({u:original.j11,k:original.j12,w:original.j22})
    basis[3,0]=(P+k*S).subs(change,simultaneous=True)
    basis[4,0]=(m-k*P).subs(change,simultaneous=True)
    basis[3,2]=(-S*w).subs(change,simultaneous=True)
    basis[4,2]=(P*w).subs(change,simultaneous=True)
    basis[4,3]=-change[S]
    if verify:
        original.zero(basis.det()-expected_determinant)
        compact=sp.Matrix(model()['inputs']).subs(change,simultaneous=True)
        original.zero(basis.T*sp.Matrix(data['inputs'])-compact)
        assert original.unit_on_chart(expected_determinant,data['unit_factors'])
    return data,change,basis


def construct_frames(degrees=(1,2)):
    """Complete R1/R2 over the entire nine-dimensional affine base."""
    from verify_cubic_cone_genus_two_cusp_double_joint_zero_relations import PIVOTS
    from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint
    data=model();frames={}
    for degree in degrees:
        if degree not in (1,2):raise ValueError(degree)
        operator,powers,denominator,monomials=relation_operator(data,degree)
        assert denominator==1
        frame,certificate=prescribed_kernel_flint(
            operator,data['parameters'],PIVOTS['two_chains','monic',degree])
        assert certificate['determinant']==1
        assert certificate['rank']==(16 if degree==1 else 36)
        assert all(x==1 for x in certificate['free_coordinates'])
        count=len(powers)
        evaluation=sp.Matrix(4,frame.rows,lambda i,j:
            sp.expand(sum(frame[j,count*i+l]*sp.prod(Y[z] for z in indices)
                          for l,indices in enumerate(powers))))
        frames[degree]=dict(operator=operator,powers=powers,denominator=denominator,
            monomials=monomials,frame=frame,certificate=certificate,matrix=evaluation)
    return data,frames


def verify_all():
    model()
    result={}
    for pattern in ('split','two_chains','one_chain'):
        data,change,basis=comparison(pattern)
        result[pattern]=dict(original_chart=data['chart'],
            exact_original_basis_identity=True,
            basis_determinant=str(sp.factor(basis.det())),
            parameter_map={str(key):str(value) for key,value in change.items()},
            old_kernel_preserved=True)
        print(pattern,'compact polynomial five sections from original chart PASS',flush=True)
    data,frames=construct_frames()
    result['uniform_relations']={str(degree):dict(original_shape=list(entry['operator'].shape),
        rank=entry['certificate']['rank'],kernel_dimension=entry['frame'].rows,
        original_unit_minor=1,free_coordinates_all_one=True,
        every_original_kernel_row_verified=True)
        for degree,entry in frames.items()}
    print('compact original R1/R2 complete 4/24 frames on entire affine base PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify_all()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
