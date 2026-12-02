#!/usr/bin/env python3
"""Two exact boundary rank drops for every centre of the ramified cusp.

2026-12-03 / v1.  The scalar parameter is 1/4.  The original five-section
frame and its self-dual presentation are regenerated, with no scratch
pickle or interpolation input.  On the chart c0=1 we prove generic rank
8 on F3=0 and rank9 on c2=0 by exact polynomial kernel identities.
The manuscript extends these upper rank bounds to the full irreducible
boundaries by closedness.  Kernel frames are not assumed to specialize
independently at every point.  Requires SymPy and python-flint.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_ramified_scalar_base import presentation
from cubic_cone_genus_two_symmetric_centre_transport import transport,upper_coefficients
from verify_cubic_cone_genus_two_ramified_scalar import input_chart


def primitive_equations(matrix,parameters):
    """Remove equation contents only over the displayed function field."""
    rows=[]
    for row in matrix.tolist():
        polynomials=[s.Poly(q,*parameters,domain=s.QQ) for q in row]
        content=s.Poly(0,*parameters,domain=s.QQ)
        for q in polynomials:content=content.gcd(q)
        rows.append([q.exquo(content).as_expr() for q in polynomials]
                    if content else [s.Integer(0)]*matrix.cols)
    return s.Matrix(rows)


def rank_certificate(matrix,parameters,expected_rank,name):
    primitive=primitive_equations(matrix,parameters)
    certificate={}
    kernel=polynomial_kernel(primitive,parameters,certificate=certificate)
    assert certificate['rank']==expected_rank
    assert kernel.shape==(10-expected_rank,10)
    domain=s.QQ.poly_ring(*parameters)
    # Check against the unmodified, un-divided original coefficient matrix.
    assert (matrix.to_DM().convert_to(domain)*kernel.T.to_DM().convert_to(domain)).is_zero_matrix
    assert all(value!=0 for value in certificate['free_coordinates'])
    print(name,'rank',expected_rank,'full original identities PASS',flush=True)
    return {'boundary':name,'generic_rank':expected_rank,
            'kernel_dimension':kernel.rows,
            'primitive_minor_rows':certificate['rows'],
            'primitive_minor_columns':certificate['columns'],
            'kernel_free_columns':certificate['free_columns'],
            'all_original_polynomial_identities':'PASS'}


def verify():
    base=presentation('cusp')
    L,N,Y=base['L'],base['N'],base['variables']
    c1,c2,c3,c4,z=s.symbols('c1 c2 c3 c4 z')
    centre=(s.Integer(1),c1,c2,c3,c4)
    data=transport(L,N,Y,centre,chart=0,verify=True)
    upper=upper_coefficients(data['matrix'],data['variables'])
    F3=Y[0]*(8*Y[3]+7*Y[4])**2+Y[4]*(8*Y[1]+7*Y[2])**2
    # Primitive linearity in Y0 proves absolute irreducibility by Gauss.
    leading=s.Poly((8*Y[3]+7*Y[4])**2,*Y[1:],domain=s.QQ)
    constant=s.Poly(Y[4]*(8*Y[1]+7*Y[2])**2,*Y[1:],domain=s.QQ)
    assert leading.gcd(constant).total_degree()==0
    sections,_,_=input_chart('cusp',s.Rational(1,4))
    t,u=s.symbols('t u')
    g=[sum(value*t**k*u**(2-j) for (j,k),value in row.items()) for row in sections]
    assert s.expand(g[0]*(8*g[3]+7*g[4])**2+g[4]*(8*g[1]+7*g[2])**2)==0

    M=8*c1+7*c2
    parameterization={c4:-z**2,c3:(z*M+7*z**2)/8}
    affine_F3=F3.subs(dict(zip(Y,centre)))
    assert s.expand(affine_F3.subs(parameterization,simultaneous=True))==0
    assert s.expand((8*c3+7*c4).subs(parameterization,simultaneous=True)-z*M)==0
    cubic_matrix=upper.T.subs(parameterization,simultaneous=True).applyfunc(s.expand)
    cubic=rank_certificate(cubic_matrix,(c1,c2,z),8,'F3=0')
    hyperplane_matrix=upper.T.subs(c2,0).applyfunc(s.expand)
    hyperplane=rank_certificate(hyperplane_matrix,(c1,c3,c4),9,'c2=0')
    return {'version':1,'date':'2026-12-03','kind':'cusp','parameter':'1/4',
            'F3':str(F3),'centre_chart':'c0=1',
            'cubic_parameterization':{str(k):str(v) for k,v in parameterization.items()},
            'inverse_parameter':'z=(8*c3+7*c4)/(8*c1+7*c2)',
            'boundaries':[cubic,hyperplane],
            'conclusion':'On det L(c)!=0, ten-component rank10 implies c2*F3(c)!=0 in all projective charts, by closedness on each irreducible boundary.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS',flush=True)


if __name__=='__main__':main()
