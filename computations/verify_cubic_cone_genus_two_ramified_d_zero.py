#!/usr/bin/env python3
"""Quadratic-remainder independence on d(C)=0, e(C)=1, b(C)c(C)!=0.

2026-12-03 / v1.  The common reduction uses three monomial unit pivots.
The cusp certificate uses a repeated quadratic root and a nonzero
constant combination.  The node certificate also uses two univariate
gcd checks.  No rational-point sampling is used.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_quartics import model,quadratic_remainder_numerators


def reduction(kind):
    data=model(kind);field=data['field']
    A,B,C=s.symbols('A B C');parameters=(A,B,C)
    Q,X,F=quadratic_remainder_numerators(data,(A,B,C,0,1),chart=4)
    n,rho,sigma,eta,zeta=data['constants']
    monomials=[X[i]*X[j] for i,j in combinations_with_replacement(range(4),2)]
    normal=lambda q:s.Poly(q,*parameters,domain=field).as_expr()
    matrix=s.Matrix([[normal(s.Poly(q,*X).coeff_monomial(mon))
                      for mon in monomials] for q in Q])
    columns=[5,2,0]  # bc, ac, a^2, in this order.
    pivot=matrix[:3,columns]
    determinant=normal(pivot.det())
    assert normal(determinant-B**8*C**14*n**3*rho**2)==0
    fractions=field.frac_field(*parameters)
    coefficient=(matrix[3,columns].to_DM().convert_to(fractions)
                 *pivot.to_DM().convert_to(fractions).inv()).to_Matrix()
    residual=(matrix.row(3)-coefficient*matrix[:3,:]).applyfunc(
        lambda q:fractions.to_sympy(fractions.from_sympy(q)))
    assert all(residual[j]==0 for j in columns)
    assert fractions.from_sympy(residual[1]+B**2*C**4*rho*(C+rho)
                                *(2*A*n*n+B-eta*n))==0
    assert fractions.from_sympy(residual[4]-B*C**4*rho*(C+rho)
                                *(A*A*n*n-A*eta*n+zeta))==0
    return {'model':data,'field':field,'parameters':parameters,'matrix':matrix,
            'pivot_columns':columns,'pivot_determinant':determinant,
            'residual':residual,'monomials':monomials}


def unit_primitive(expression,variables,field,invertible=()):
    """Normalize a polynomial after removing only declared monomial units."""
    fractions=field.frac_field(*variables)
    expression=fractions.to_sympy(fractions.from_sympy(expression))
    numerator,denominator=s.fraction(expression)
    den=s.Poly(denominator,*variables,domain=field)
    assert len(den.monoms())==1
    assert all(power==0 or var in invertible for var,power in zip(variables,den.monoms()[0]))
    poly=s.Poly(numerator,*variables,domain=field)
    if poly.is_zero:return poly
    powers=[min(mon[i] for mon in poly.monoms()) if var in invertible else 0
            for i,var in enumerate(variables)]
    factor=s.prod(var**power for var,power in zip(variables,powers))
    return s.Poly(poly.as_expr()/factor,*variables,domain=field).monic()


def node_certificate():
    data=reduction('node');A,B,C=data['parameters'];field=data['field'];R=data['residual']
    root=s.sqrt(2);rho=(1+root)/2
    # If C+rho !=0, the two displayed residual coefficients force these cases.
    assert s.expand(4*A*A-6*A+2-(2*A-1)*(2*A-2))==0
    branches=[]
    for av,bv in [(s.Integer(1),s.Integer(-2)),(s.Rational(1,2),s.Integer(2))]:
        assert 8*av+bv-6==0 and 4*av*av-6*av+2==0
        polys=[unit_primitive(R[j].subs({A:av,B:bv}), (C,),field,(C,)) for j in (6,7)]
        gcd=s.gcd(*polys).monic();assert gcd.as_expr()==1
        branches.append({'A':str(av),'B':str(bv),'residual_columns':[6,7],
                         'unit_normalized_polynomials':[str(s.factor(p.as_expr(),extension=root)) for p in polys],
                         'gcd':'1'})

    # On C=-rho, three further residual coefficients already give a unit.
    p3,p7,p8=[unit_primitive(R[j].subs(C,-rho),(A,B),field,(B,)).as_expr()
             for j in (3,7,8)]
    expected3=A*A+A*B/4+A*(-3+root)+B*(-s.Rational(3,8)+root/8)-3*root/4+s.Rational(7,4)
    expected7=B-10*root/7+s.Rational(12,7)
    expected8=A*A+A*B/4+A*(-3+root)+s.Rational(1,2)
    for got,want in zip((p3,p7,p8),(expected3,expected7,expected8)):
        assert s.Poly(got-want,A,B,domain=field).is_zero
    constant=(9-6*root)/4
    assert s.Poly(p3-p8-(root-3)*p7/8-constant,A,B,domain=field).is_zero
    assert field.from_sympy(constant)!=0
    return {'kind':'node','field':'QQ(sqrt(2))','centre':['A','B','C','0','1'],
            'open_conditions':['B!=0','C!=0'],
            'pivot_columns':data['pivot_columns'],'pivot_determinant':str(data['pivot_determinant']),
            'first_residual_conditions':['(C+rho)*(8*A+B-6)','(C+rho)*(4*A^2-6*A+2)'],
            'branches_off_C_minus_rho':branches,
            'boundary_polynomials':[str(q) for q in (p3,p7,p8)],
            'boundary_constant_combination':'p3-p8-(sqrt(2)-3)*p7/8',
            'boundary_nonzero_constant':str(constant),
            'conclusion':'The four quadratic remainders are independent at every centre with d=0,e=1,F!=0.'}


def cusp_certificate():
    data=reduction('cusp');A,B,C=data['parameters'];field=data['field'];R=data['residual']
    # Away from C=-11 the two displayed residual coefficients force B=0,
    # which contradicts the open condition F=B*C^2 !=0.
    assert s.expand(16*A*A-16*A+4-4*(2*A-1)**2)==0
    assert (32*A+B-16).subs(A,s.Rational(1,2))==B

    p3,p7,p8=[unit_primitive(R[j].subs(C,-11),(A,B),field,(B,)).as_expr()
             for j in (3,7,8)]
    expected3=(352*A*A+22*A*B-288*A-9*B+56)/352
    expected7=B+s.Rational(32,99)
    expected8=(176*A*A+11*A*B-144*A+44)/176
    for got,want in zip((p3,p7,p8),(expected3,expected7,expected8)):
        assert s.Poly(got-want,A,B,domain=field).is_zero
    constant=-s.Rational(10,121)
    assert s.Poly(p3-p8+s.Rational(9,352)*p7-constant,A,B,domain=field).is_zero
    return {'kind':'cusp','field':'QQ','centre':['A','B','C','0','1'],
            'open_conditions':['B!=0','C!=0'],
            'pivot_columns':data['pivot_columns'],'pivot_determinant':str(data['pivot_determinant']),
            'first_residual_conditions':['(C+11)*(32*A+B-16)','(C+11)*(16*A^2-16*A+4)'],
            'off_C_minus_11':'A=1/2 forces B=0, contradicting F!=0.',
            'boundary_polynomials':[str(q) for q in (p3,p7,p8)],
            'boundary_constant_combination':'p3-p8+(9/352)*p7',
            'boundary_nonzero_constant':str(constant),
            'conclusion':'The four quadratic remainders are independent at every centre with d=0,e=1,F!=0.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--json',type=Path)
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    args=parser.parse_args();kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    results=[node_certificate() if kind=='node' else cusp_certificate() for kind in kinds]
    result={'version':1,'date':'2026-12-03','results':results}
    if args.json:args.json.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: quadratic-remainder independence on d=0 for '+', '.join(kinds)+'.')


if __name__=='__main__':
    main()
