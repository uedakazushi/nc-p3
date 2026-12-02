#!/usr/bin/env python3
"""Five uniform node quartics with A*E+B*C-D**2=0.

2026-12-03 / v1. All h,r,tau,u,w are retained, with only
r*tau*(r-tau)!=0 and g12=1, det(G)=r/tau. One finite residual
root h plus one infinity; double infinity is not covered.

The generic kernel is used only to construct polynomial relations.
All-parameter independence follows from a unit coefficient minor;
the quadratic identity is checked in the original polynomial ring.
No constant full-kernel dimension is inferred at special parameters.
Requires the opt-in row_priority keyword of polynomial_kernel.
"""
from __future__ import annotations

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel


def input_operator(data):
    variables=data['source_variables']
    parameters=data['parameters']
    ground=sp.QQ.poly_ring(*parameters)
    original=[sp.Poly(f,*variables) for f in data['inputs']]
    denominator=sp.lcm([sp.denom(c) for f in original for c in f.coeffs()])
    assert source.unit_on_chart(denominator,'node')
    inputs=[sp.Poly(sp.expand(f.as_expr()*denominator),*variables,domain=ground)
            for f in original]
    indices=list(combinations_with_replacement(range(5),4))
    powers=[tuple(index.count(i) for i in range(5)) for index in indices]
    products=[]
    for index in indices:
        product=sp.Poly(1,*variables,domain=ground)
        for i in index:
            product*=inputs[i]
        products.append(product.as_dict())
    monomials=sorted(set().union(*(p.keys() for p in products)))
    operator=sp.Matrix([[p.get(m,0) for p in products] for m in monomials])
    return operator,powers,monomials,denominator


def construct_and_verify(verbose=True):
    data=source.model('node')
    parameters=data['parameters']
    ground=sp.QQ.poly_ring(*parameters)
    r,tau,u=source.r,source.tau,source.u
    operator,powers,source_monomials,denominator=input_operator(data)
    assert operator.shape==(97,70)
    certificate={}
    F=polynomial_kernel(operator,parameters,certificate=certificate,
             verbose=verbose,name='node-I4',
             row_priority=[m[1] for m in source_monomials])
    assert F.shape==(5,70) and certificate['rank']==65
    assert certificate['free_columns']==[16,28,39,45,46]
    expected_free=[r**2*tau**7*u,r*tau**5*u,r**2*tau**7,r*tau**6,r*tau**6]
    assert all(sp.expand(x-y)==0 for x,y in zip(certificate['free_coordinates'],expected_free))
    # The quotient by u is performed in the polynomial ring, not by
    # specialization of a rational expression at u=0.
    ue=ground.from_sympy(u)
    r3=ground.from_sympy(r**3)
    H0=[]
    for j in range(F.cols):
        numerator=ground.from_sympy(F[0,j])-r3*ground.from_sympy(F[1,j])
        H0.append(numerator.exquo(ue).as_expr())
    H=sp.Matrix.vstack(sp.Matrix([H0]),F[1,:],F[2,:],F[3,:],F[4,:]-r*F[3,:])
    k=r**2*tau*u-1
    quartics=sp.Matrix.vstack(
        H[0,:]-r*tau**2*u*H[1,:]+2*r**2*tau*H[3,:]-r**2*H[4,:],
        H[1,:],
        tau*(H[2,:]-r**2*tau*H[1,:]-2*k*H[3,:]),
        r*tau*H[3,:],
        H[4,:])
    original=operator.to_DM().convert_to(ground)
    frame=quartics.T.to_DM().convert_to(ground)
    assert (original*frame).is_zero_matrix
    selected=[(2,1,1,0,0),(1,1,2,0,0),(1,2,0,0,1),
              (1,1,1,0,1),(0,1,3,0,0)]
    columns=[powers.index(m) for m in selected]
    minor=quartics[:,columns].to_DM().convert_to(ground).det().as_expr()
    assert sp.expand(minor-r**16*tau**28)==0
    variables=data['variables']
    polys=[sp.Poly.from_dict({m:quartics[i,j] for j,m in enumerate(powers)},
                            variables,domain=ground) for i in range(5)]
    A,B,C,D,E=polys
    assert (A*E+B*C-D**2).is_zero
    target=sp.symbols('Z0:5')
    relation=target[0]*target[4]+target[1]*target[2]-target[3]**2
    assert sp.hessian(relation,target).det()==-2
    # The a-degree order is useful for independent inspection of the frame.
    a=variables[0]
    degrees=[sp.Poly(p.as_expr(),a).degree() for p in polys]
    assert degrees==[2,1,1,1,0]
    result={'kind':'node','scope':'all finite nonzero distinct r,tau and every h,u,w',
       'parameters':list(map(str,parameters)),
       'input_operator_shape':list(operator.shape),
       'input_denominator':str(denominator),
       'generic_quartic_kernel_dimension':5,
       'generic_kernel_only_used_for_construction':True,
       'polynomial_divisibility_by_u_checked':True,
       'original_substitution_identity_checked':True,
       'uniform_coefficient_minor':str(r**16*tau**28),
       'independent_quartics_at_every_parameter':5,
       'quadratic_identity':'A*E+B*C-D**2 = 0',
       'quadratic_relation_hessian_determinant':-2,
       'degree_in_a':degrees,
       'double_infinity_included':False,
       'full_special_fibre_I4_dimension_asserted':False,
       'noncyclic_support_bound_asserted':False}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    result=construct_and_verify(not args.quiet)
    print('PASS node all parameters: five independent quartics; A*E+B*C-D**2=0;',
          'coefficient minor r**16*tau**28; Hessian determinant -2.',flush=True)
    if args.json:
        args.json.write_text(json.dumps({'date':'2026-12-03','version':1,
           'arithmetic':'exact polynomial ring, no cache or specialization',
           'result':result},ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':
    main()
