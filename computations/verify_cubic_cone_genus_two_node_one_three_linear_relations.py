#!/usr/bin/env python3
"""All-parameter original linear relations for nodal T=1,(1,3).

2026-12-03 / v1. Both allowed proximity patterns and both base-point-free
quadratic-pencil charts have rank 16 and kernel dimension 4. This imposes
NO additional joint equation: only the original GL2 and pencil open
conditions are used. In particular no determinant condition from (1,1)
is reused. A few invertible row/column operations expose a unit 16-minor.
The complete kernel is lifted back and checked in every ORIGINAL row.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel


PIVOTS={
 ('separate','constant'):[(0,5),(1,0),(4,8),(5,3),(6,2),(7,6),(8,1),(9,4),
     (11,11),(12,14),(13,17),(14,16),(15,19),(16,7),(19,12),(18,15)],
 ('separate','mixed'):[(0,5),(1,0),(4,8),(5,3),(6,2),(7,6),(8,1),(9,12),
     (11,9),(12,4),(13,17),(14,14),(17,19),(19,11),(16,7),(15,10)],
 ('chain','constant'):[(0,5),(1,0),(3,6),(4,1),(5,2),(6,9),(7,4),(8,3),
     (10,14),(11,13),(12,17),(13,19),(14,18),(17,8),(15,7),(16,16)],
 ('chain','mixed'):[(0,5),(1,0),(3,6),(4,1),(5,2),(6,8),(7,3),(8,12),
     (10,9),(11,4),(12,17),(13,14),(16,19),(18,13),(15,7),(14,15)],
}


def relations(pattern='separate',pencil='mixed',verify_source=True):
    """Return data, original operator, complete polynomial frame, L, certificate.

    The returned L is a 4x4 complete linear evaluation frame over the
    original allowed localization. All remaining parameter values, including
    alpha=lam=0 and zero entries of the invertible joint, are retained.
    """
    data=source.model(pattern,pencil,verify=verify_source)
    original,powers,denominator,monomials=source.relation_operator(data,1,True)
    r,alpha,lam,beta=source.r,source.alpha,source.lam,source.beta
    eta_A,eta_B=source.eta_A,source.eta_B
    G=data['joint_matrix'];Delta=sp.factor(G.det());chi=eta_B**2-eta_A
    left=sp.eye(original.rows);right=sp.eye(original.cols)
    if pattern=='separate' and pencil=='constant':
        right[:,7]=right[:,7]-alpha*right[:,9]
        right[:,15]=right[:,15]-right[:,13]
        block=G.adjugate()*left[[18,19],:]
        left[18,:]=block[0,:];left[19,:]=block[1,:]
        expected_left,expected_right,expected_minor=Delta,sp.Integer(1),r**51*chi*Delta**2
    elif pattern=='separate':
        right[:,7]=r*right[:,7]+(eta_A-alpha*r)*right[:,13]
        right[:,10]=r*right[:,10]+(alpha*lam*r-1)*right[:,13]
        expected_left,expected_right,expected_minor=sp.Integer(1),r**2,-r**39
    else:
        right[:,7]=beta*right[:,7]+right[:,10]
        block=right[:,[15,16]]*G.adjugate()
        right[:,15]=block[:,0];right[:,16]=block[:,1]
        expected_left,expected_right=sp.Integer(1),beta*Delta
        expected_minor=beta**17*r**54*Delta if pencil=='constant' else -beta**17*r**38*Delta
    source.zero(left.det()-expected_left);source.zero(right.det()-expected_right)
    assert source.unit_on_chart(expected_left,data['unit_factors'])
    assert source.unit_on_chart(expected_right,data['unit_factors'])
    transformed=(left*original*right).applyfunc(sp.expand)
    kernel,certificate=prescribed_kernel(transformed,data['parameters'],PIVOTS[pattern,pencil])
    source.zero(certificate['determinant']-expected_minor)
    assert certificate['rank']==16 and kernel.rows==4
    assert source.unit_on_chart(certificate['determinant'],data['unit_factors'])
    assert all(source.unit_on_chart(x,data['unit_factors']) for x in certificate['free_coordinates'])
    frame=(right*kernel.T).T.applyfunc(sp.expand)
    ring=sp.QQ.poly_ring(*data['parameters'])
    assert (original.to_DM().convert_to(ring)*frame.T.to_DM().convert_to(ring)).is_zero_matrix
    Y=data['variables']
    evaluation=sp.Matrix(4,4,lambda i,q:sum(frame[q,5*i+k]*Y[k] for k in range(5)))
    normalized=(evaluation*sp.diag(*[1/x for x in certificate['free_coordinates']])).applyfunc(sp.factor)
    assert all(source.unit_on_chart(sp.denom(sp.cancel(x)),data['unit_factors']) for x in normalized)
    certificate.update(original_shape=list(original.shape),original_denominator=denominator,
        original_operator_kernel_verified=True,row_change_determinant=expected_left,
        column_change_determinant=expected_right,transformed_unit_minor=expected_minor,
        transformed_free_coordinates=certificate['free_coordinates'],
        all_parameter_complete_frame=True,additional_joint_equation_required=False,
        original_monomials=monomials,powers=powers)
    return data,original,frame,normalized,certificate


def verify():
    sample={source.r:2,source.alpha:3,source.lam:5,source.beta:7,
        source.g11:2,source.g12:3,source.g21:5,source.g22:11,
        source.eta_A:2,source.eta_B:3}
    results={}
    for pattern in ('separate','chain'):
        for pencil in ('constant','mixed'):
            data,original,frame,L,certificate=relations(pattern,pencil)
            assert original.subs(sample,simultaneous=True).rank()==16
            key=pattern+'_'+pencil
            results[key]=dict(original_shape=certificate['original_shape'],
                original_denominator=str(certificate['original_denominator']),
                uniform_rank=16,uniform_kernel_dimension=4,
                row_change_determinant=str(certificate['row_change_determinant']),
                column_change_determinant=str(certificate['column_change_determinant']),
                transformed_unit_minor=str(sp.factor(certificate['transformed_unit_minor'])),
                transformed_free_coordinates=list(map(str,certificate['transformed_free_coordinates'])),
                original_operator_kernel_verified=True,all_parameter_complete_frame=True,
                sample_rational_rank=16,additional_joint_equation_required=False,
                no_one_one_determinant_condition_used=True)
            print(key,'original R1 rank16/kernel4 on the entire allowed base PASS',flush=True)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
