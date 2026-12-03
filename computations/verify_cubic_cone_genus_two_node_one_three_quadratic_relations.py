#!/usr/bin/env python3
"""Complete original quadratic frames on the reduced nodal (1,3) charts.

2026-12-03 / v1. The original source has eta=(0,1,0), det G=-r
(separate) or r/beta (chain). The charts g11!=0 and g12!=0 cover GL2.
All four raw coefficient matrices have a unit 36-minor and a complete
24-vector kernel. No alpha, lambda, or extra joint entry is inverted.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel
from verify_cubic_cone_genus_two_node_one_three_linear_relations import relations as linear_relations


PIVOTS={
 ('separate','g11'):[(20,9),(25,54),(19,39),(39,59),(35,44),(33,56),(0,15),(1,0),
  (28,41),(30,24),(42,29),(13,10),(29,11),(23,36),(37,26),(5,18),(10,16),(6,17),
  (7,2),(18,40),(34,47),(12,25),(36,14),(31,38),(11,27),(32,43),(40,49),(26,35),
  (22,28),(17,4),(16,31),(21,20),(24,3),(41,21),(27,19),(45,23)],
 ('separate','g12'):[(20,9),(25,54),(19,39),(39,59),(35,44),(33,56),(0,15),(1,0),
  (28,41),(30,24),(42,29),(13,10),(44,20),(46,16),(38,21),(29,11),(23,36),(37,26),
  (34,51),(24,40),(7,2),(18,25),(5,18),(6,17),(36,14),(31,38),(40,53),(11,27),
  (41,50),(32,8),(26,35),(43,23),(45,45),(22,28),(17,4),(16,19)],
 ('chain','g11'):[(17,9),(22,54),(23,42),(16,39),(11,2),(28,43),(39,29),(32,44),
  (18,27),(36,28),(20,40),(34,26),(0,15),(1,0),(25,41),(30,56),(14,25),(3,16),
  (27,24),(12,18),(10,32),(31,47),(19,12),(13,22),(26,11),(21,10),(4,30),(8,20),
  (9,21),(24,13),(29,14),(33,49),(15,17),(38,3),(37,19),(42,23)],
 ('chain','g12'):[(17,9),(22,54),(23,42),(16,39),(11,2),(28,43),(39,29),(32,44),
  (18,27),(36,28),(20,40),(34,26),(0,15),(1,0),(25,41),(30,56),(14,25),(3,16),
  (41,20),(27,24),(12,18),(10,32),(19,12),(13,22),(24,13),(26,11),(31,51),(21,10),
  (4,30),(9,21),(29,14),(33,53),(15,3),(38,17),(37,23),(42,19)],
}


def relations(pattern='separate',matrix_chart='g11',verify_source=True):
    """Return data, raw operator, polynomial kernel frame, normalized N2, cert."""
    data=source.reduced_model(pattern,matrix_chart,verify=verify_source)
    original,powers,denominator,monomials=source.relation_operator(data,2,True)
    frame,certificate=prescribed_kernel(original,data['parameters'],PIVOTS[pattern,matrix_chart])
    r,beta,g11,g12=source.r,source.beta,source.g11,source.g12
    expected={('separate','g11'):-g11**74*r**157,('separate','g12'):g12**78*r**149,
      ('chain','g11'):-beta**76*g11**74*r**85,('chain','g12'):-beta**78*g12**76*r**85}[pattern,matrix_chart]
    source.zero(certificate['determinant']-expected)
    assert certificate['rank']==36 and frame.rows==24
    assert source.unit_on_chart(expected,data['unit_factors'])
    assert source.unit_on_chart(denominator,data['unit_factors'])
    assert all(source.unit_on_chart(x,data['unit_factors']) for x in certificate['free_coordinates'])
    n=len(powers);Y=data['variables']
    evaluation=sp.Matrix(4,frame.rows,lambda i,q:sum(frame[q,n*i+h]*sp.prod(Y[z] for z in inds)
        for h,inds in enumerate(powers)))
    normalized=(evaluation*sp.diag(*[1/x for x in certificate['free_coordinates']])).applyfunc(sp.factor)
    certificate.update(original_shape=list(original.shape),original_denominator=denominator,
        all_parameter_complete_frame=True,powers=powers,original_monomials=monomials)
    return data,original,frame,normalized,certificate


def construct_frames(pattern='separate',matrix_chart='g11',verify_source=True):
    """Return data, complete L, complete N2, and the quadratic certificate.

    The linear frame is specialized only along original chart units from the
    already verified all-parameter frame. The quadratic frame is rebuilt.
    """
    data,original,frame,N,certificate=relations(pattern,matrix_chart,verify_source)
    _,_,_,L,_=linear_relations(pattern,'mixed',verify_source=verify_source)
    L=L.subs(data['parameter_substitution'],simultaneous=True).applyfunc(sp.factor)
    assert all(source.unit_on_chart(sp.denom(sp.cancel(x)),data['unit_factors']) for x in L)
    return data,L,N,certificate


def verify():
    results={}
    for pattern in ('separate','chain'):
        for chart in ('g11','g12'):
            data,original,frame,N,certificate=relations(pattern,chart)
            key=pattern+'_'+chart
            results[key]=dict(original_shape=certificate['original_shape'],
                original_denominator=str(certificate['original_denominator']),
                uniform_rank=36,uniform_kernel_dimension=24,
                original_unit_minor=str(sp.factor(certificate['determinant'])),
                free_coordinates=list(map(str,certificate['free_coordinates'])),
                original_operator_kernel_verified=True,all_parameter_complete_frame=True,
                alpha_lambda_zero_retained=pattern=='separate',
                only_original_chart_units_inverted=True)
            print(key,'complete original R2 rank36/kernel24 PASS',flush=True)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
