#!/usr/bin/env python3
"""All residual quadratic charts of the n0=2 free-branch H7.

2026-12-03 / v1.  Monic residual factors give a uniform H5.  The two
nonmonic factors give H5 on the opens h!=0 or r+rho!=0, and H6 on their
common rank-drop locus.  Only geometric chart units are inverted.
No root discriminant or b^2+1 is inverted.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_two as parent

common=parent.common
t,U,V=parent.t,parent.U,parent.V
b,g,r,h,ell,rho=parent.b,parent.g,parent.r,parent.h,parent.ell,parent.rho
c,d=sp.symbols('c_res d_res')
CHARTS=(('monic','all'),('linear','h'),('linear','rho_r'),
        ('square','h'),('square','rho_r'),('linear','rank_drop'),('square','rank_drop'))


def model(factor='monic',chart='all',verify=True):
    """Return a complete original H5/H6 on one of the seven charts."""
    if (factor,chart) not in CHARTS:raise ValueError((factor,chart))
    base=parent.model(verify=verify)
    values=base['raw_coefficients']
    base_conditions=base['constraints']
    parameter_substitution={h:0,r:-rho} if chart=='rank_drop' else {}
    values=values.subs(parameter_substitution,simultaneous=True).applyfunc(sp.cancel)
    base_conditions=base_conditions.subs(parameter_substitution,simultaneous=True)
    A,B,T,B3,C3,C4,C5=parent.Y
    units=[b,b-1,b+1]
    if chart=='h':
        values=values.subs(B,-(rho+r)*A/h).applyfunc(sp.cancel)
        units.append(h)
    elif chart=='rho_r':
        values=values.subs(A,-h*B/(rho+r)).applyfunc(sp.cancel)
        units.append(rho+r)

    evaluated=common.evaluate(values,rho)
    if factor=='monic':
        values=values.subs({B3:c*evaluated[0]-evaluated[1].subs(B3,0),
                           C5:d*evaluated[0]-evaluated[2].subs(C5,0)},
                          simultaneous=True).applyfunc(sp.cancel)
        free_indices=[0,1,2,4,5]
        q=sp.Matrix([1,c,d])
    elif factor=='linear':
        values=values.subs(C5,c*evaluated[1]-evaluated[2].subs(C5,0)).applyfunc(sp.cancel)
        free_indices=([0,1,2,3,4,5] if chart=='rank_drop' else
                      [0,2,3,4,5] if chart=='h' else [1,2,3,4,5])
        q=sp.Matrix([0,1,c])
    else:
        values=values.subs(B3,-evaluated[1].subs(B3,0)).applyfunc(sp.cancel)
        free_indices=([0,1,2,4,5,6] if chart=='rank_drop' else
                      [0,2,4,5,6] if chart=='h' else [1,2,4,5,6])
        q=sp.Matrix([0,0,1])
    free_values=[parent.Y[i] for i in free_indices]
    dimension=len(free_values)
    frame=values.jacobian(free_values).applyfunc(sp.cancel)
    monomials=sp.Matrix([U**2,t*U**2]+[t**i*U*V for i in range(4)]
                        +[t**i*V**2 for i in range(6)])
    inputs=[sp.expand((monomials.T*frame[:,i])[0]) for i in range(dimension)]

    raw=sp.Matrix(sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5'))
    raw_evaluation=common.evaluate(raw,rho)
    if factor=='monic':
        residual=sp.Matrix([raw_evaluation[1]-c*raw_evaluation[0],
                            raw_evaluation[2]-d*raw_evaluation[0]])
    elif factor=='linear':
        residual=sp.Matrix([raw_evaluation[0],raw_evaluation[2]-c*raw_evaluation[1]])
    else:
        residual=sp.Matrix([raw_evaluation[0],raw_evaluation[1]])
    # On the rank-drop locus the U^2 evaluation is already identically
    # zero modulo the five old conditions; retain one independent row.
    independent_residual=residual[1:,0] if chart=='rank_drop' else residual
    constraints=base_conditions.col_join(sp.Matrix(independent_residual).jacobian(raw))
    free_matrix=base['free_matrix'][free_indices,:]
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))-{t,U,V},
                            key=sp.default_sort_key))
    determinant=None
    if verify:
        common.zero(constraints*frame)
        common.zero(residual.jacobian(raw)*frame)
        common.zero(free_matrix*frame-sp.eye(dimension))
        determinant,_=common.unit_determinant(constraints.col_join(free_matrix),units)
        assert constraints.rows==12-dimension
        assert common.unit_on_chart(determinant,units)
        restriction=raw_evaluation.jacobian(raw)*frame
        pivot=0 if factor=='monic' else 1 if factor=='linear' else 2
        common.zero(restriction-q*restriction[pivot,:])
        # No input coordinate is ever reused as a geometric parameter.
        assert not (set(parameters)&set(sp.symbols('z0:'+str(dimension))))
    return dict(kind='cusp_double_joint_free_two_residual',factor=factor,chart=chart,
        inputs=inputs,coefficient_frame=frame,source_variables=(t,U,V),
        variables=sp.symbols('z0:'+str(dimension)),parameters=parameters,
        unit_factors=tuple(units),old_kernel=[t*U,V,t**2*V,t**3*V],
        raw_variables=tuple(raw),raw_coefficients=values,constraints=constraints,
        full_residual_constraints=residual.jacobian(raw),free_matrix=free_matrix,
        free_indices=free_indices,dimension=dimension,residual_factor=q,
        augmented_determinant=determinant,
        original_joint=data_joint(base,parameter_substitution))


def data_joint(base,substitution):
    """Keep the original joint coefficients even when a chart has H6."""
    return dict(r=sp.sympify(r).subs(substitution),h=sp.sympify(h).subs(substitution),
                g=g,ell=ell,mu=base['mu'].subs(substitution,simultaneous=True))


def relation_operator(data,degree=1,with_kernel=True):
    """All original products for either five or six inputs, with unit denominators."""
    variables=data['source_variables'];parameters=data['parameters']
    ring=sp.QQ.poly_ring(*parameters)
    raw=[sp.Poly(f,*variables) for f in data['inputs']]
    denominator=sp.lcm([sp.denom(coef) for f in raw for coef in f.coeffs()])
    assert common.unit_on_chart(denominator,data['unit_factors'])
    inputs=[sp.Poly.from_dict({mon:sp.cancel(coef*denominator) for mon,coef in f.terms()},
                             variables,domain=ring) for f in raw]
    kernels=([sp.Poly(k,*variables,domain=ring) for k in data['old_kernel']]
             if with_kernel else [sp.Poly(1,*variables,domain=ring)])
    powers=list(combinations_with_replacement(range(len(inputs)),degree))
    products=[]
    for kernel in kernels:
        for indices in powers:
            value=kernel
            for index in indices:value*=inputs[index]
            products.append(value.as_dict())
    monomials=sorted(set().union(*(set(value) for value in products)))
    matrix=sp.Matrix([[value.get(mon,0) for value in products] for mon in monomials])
    return matrix,powers,denominator**degree,monomials


def verify_all():
    result={}
    for factor,chart in CHARTS:
        data=model(factor,chart)
        key=factor+'_'+chart
        result[key]=dict(dimension=data['dimension'],
            parameters=list(map(str,data['parameters'])),
            units=list(map(str,data['unit_factors'])),
            original_augmented_determinant=str(data['augmented_determinant']),
            original_full_constraints_verified=True,free_coordinates_identity=True,
            rho_zero_and_residual_double_roots_retained=True,
            input_parameter_names_disjoint=True)
        print(key,'complete original H'+str(data['dimension']),'PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify_all()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
